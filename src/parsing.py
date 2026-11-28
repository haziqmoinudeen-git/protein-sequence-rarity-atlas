# SPDX-License-Identifier: MIT
"""Streaming parsing and validation of ProteinGym substitution and indel assays."""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

from .config import AA, AA_INDEX

MUT_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


class MutationError(ValueError):
    """Raised when a mutation annotation is malformed or disagrees with the reference."""


def parse_mutation_string(s: str, ref: str) -> Tuple[Tuple[int, str, str], ...]:
    """Parse 'A16C' or 'A16C:G17D' and validate every token against *ref*.

    Returns zero-based positions, reference residues and alternative residues.
    Synonymous tokens (a == b) are ignored rather than treated as substitutions.
    """
    if s is None:
        raise MutationError("missing mutation annotation")
    tokens = str(s).strip().split(":")
    if not tokens or any(t == "" for t in tokens):
        raise MutationError("empty mutation token")
    out = []
    seen = set()
    for token in tokens:
        m = MUT_RE.fullmatch(token)
        if not m:
            raise MutationError(f"malformed token {token!r}")
        a, p, b = m.groups()
        p = int(p) - 1
        if a not in AA_INDEX or b not in AA_INDEX:
            raise MutationError(f"non-canonical residue in {token!r}")
        if p < 0 or p >= len(ref):
            raise MutationError(f"position out of range in {token!r}")
        if ref[p] != a:
            raise MutationError(f"reference mismatch in {token!r}: expected {ref[p]}")
        if p in seen:
            raise MutationError(f"repeated position in {s!r}")
        seen.add(p)
        if a != b:
            out.append((p, a, b))
    if not out:
        raise MutationError(f"no non-synonymous substitution in {s!r}")
    return tuple(out)


def parse_region(region: str, L: int, observed: np.ndarray | None = None) -> Dict[str, object]:
    """Resolve the experimentally characterised region.

    Metadata coordinates are authoritative.  If observed mutations extend beyond
    the annotated region, the region is expanded and the discrepancy is recorded.
    """
    meta_start, meta_end, expanded = 1, L, False
    if isinstance(region, str) and re.fullmatch(r"\d+-\d+", region.strip()):
        a, b = map(int, region.strip().split("-"))
        if 1 <= a <= b <= L:
            meta_start, meta_end = a, b
    if observed is not None and len(observed):
        obs_min, obs_max = int(np.min(observed)) + 1, int(np.max(observed)) + 1
        if obs_min < meta_start or obs_max > meta_end:
            meta_start = min(meta_start, obs_min)
            meta_end = max(meta_end, obs_max)
            expanded = True
    return {
        "region_start": int(meta_start),
        "region_end": int(meta_end),
        "region_length": int(meta_end - meta_start + 1),
        "region_expanded": bool(expanded),
    }


def _new_token_cache():
    return {}


def parse_assay(zf, member: str, meta: pd.Series, max_seq_check: int = 250) -> Dict[str, object]:
    """Parse one processed substitution assay.

    Only scalar measurements and short mutation strings are retained; variant
    protein sequences are never stored.  A deterministic sample is reconstructed
    and checked against ``mutated_sequence``.
    """
    ref = str(meta.target_seq)
    L = len(ref)
    ident = str(meta.DMS_id)

    single_pos = []
    single_alt = []
    single_score = []
    single_y = []
    seen_single = set()
    duplicate_single = 0
    invalid = 0
    invalid_examples = []
    token_cache = _new_token_cache()

    depth_n: Dict[int, int] = {}
    depth_k: Dict[int, int] = {}
    observed_all = set()
    observed_single = set()
    total_rows = 0
    functional_total = 0
    unique_annotations = 0
    seen_annotation_sample = set()
    n_multi_rows = 0

    def _token(tok):
        cached = token_cache.get(tok, "MISS")
        if cached != "MISS":
            return cached
        m = MUT_RE.fullmatch(tok)
        if not m:
            token_cache[tok] = None
            return None
        a, p, b = m.groups()
        p = int(p) - 1
        if a not in AA_INDEX or b not in AA_INDEX or p < 0 or p >= L or ref[p] != a:
            token_cache[tok] = None
            return None
        val = (p, a, b)
        token_cache[tok] = val
        return val

    cols = ["mutant", "DMS_score", "DMS_score_bin"]
    for chunk in pd.read_csv(zf.open(member), usecols=cols, chunksize=50000):
        # pandas can return an extra unnamed column in rare files; coerce explicitly.
        mutants = chunk["mutant"].astype(str).to_numpy()
        scores = pd.to_numeric(chunk["DMS_score"], errors="coerce").to_numpy()
        bins = pd.to_numeric(chunk["DMS_score_bin"], errors="coerce").to_numpy()
        for mut, score, y in zip(mutants, scores, bins):
            total_rows += 1
            if not np.isfinite(score) or y not in (0, 1):
                invalid += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append(f"invalid score/label: {mut}")
                continue
            y = int(y)
            functional_total += y
            tokens = str(mut).strip().split(":")
            parsed = []
            bad = False
            for tok in tokens:
                v = _token(tok)
                if v is None:
                    bad = True
                    break
                parsed.append(v)
            if bad or not parsed:
                invalid += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append(f"invalid annotation: {mut}")
                continue
            # Reference-coordinate validity already checked per token.  Repeated
            # positions are rejected here.
            if len({p for p, a, b in parsed}) != len(parsed):
                invalid += 1
                if len(invalid_examples) < 10:
                    invalid_examples.append(f"repeated position: {mut}")
                continue
            d = len(parsed)
            depth_n[d] = depth_n.get(d, 0) + 1
            depth_k[d] = depth_k.get(d, 0) + y
            if len(seen_annotation_sample) < 2_000_000:
                if mut not in seen_annotation_sample:
                    seen_annotation_sample.add(mut)
                    unique_annotations += 1
            if d == 1:
                p, a, b = parsed[0]
                if a == b:
                    continue
                key = (p, b)
                if key in seen_single:
                    duplicate_single += 1
                    continue
                seen_single.add(key)
                single_pos.append(p)
                single_alt.append(AA_INDEX[b])
                single_score.append(score)
                single_y.append(y)
                observed_single.add(p)
                observed_all.add(p)
            else:
                n_multi_rows += 1
                observed_all.update(p for p, a, b in parsed)

    single_pos = np.asarray(single_pos, dtype=np.int32)
    single_alt = np.asarray(single_alt, dtype=np.int8)
    single_score = np.asarray(single_score, dtype=np.float32)
    single_y = np.asarray(single_y, dtype=np.int8)

    # Deterministic sequence-reconstruction check on a sample.
    seq_checked = 0
    seq_mismatches = 0
    try:
        sample = pd.read_csv(zf.open(member), usecols=["mutant", "mutated_sequence"], nrows=max_seq_check)
        for mut, seq in zip(sample["mutant"].astype(str), sample["mutated_sequence"].astype(str)):
            try:
                toks = parse_mutation_string(mut, ref)
            except MutationError:
                continue
            rec = list(ref)
            for p, a, b in toks:
                rec[p] = b
            seq_checked += 1
            if "".join(rec) != seq:
                seq_mismatches += 1
    except Exception:
        pass

    region = parse_region(str(meta.region_mutated), L, np.asarray(sorted(observed_all), dtype=int) if observed_all else None)
    max_depth = max(depth_n) if depth_n else 0
    return {
        "DMS_id": ident,
        "ref_length": L,
        "single_pos": single_pos,
        "single_alt": single_alt,
        "single_score": single_score,
        "single_y": single_y,
        "n_rows": total_rows,
        "n_unique_annotations": unique_annotations,
        "n_single": int(len(single_pos)),
        "n_multi": int(n_multi_rows),
        "duplicate_single_annotations": int(duplicate_single),
        "invalid_annotations": int(invalid),
        "invalid_examples": invalid_examples,
        "depth_n": {int(k): int(v) for k, v in sorted(depth_n.items())},
        "depth_k": {int(k): int(v) for k, v in sorted(depth_k.items())},
        "max_depth": int(max_depth),
        "functional_total": int(functional_total),
        "nonfunctional_total": int(total_rows - functional_total),
        "observed_positions_all": np.asarray(sorted(observed_all), dtype=np.int32),
        "observed_positions_single": np.asarray(sorted(observed_single), dtype=np.int32),
        "seq_checked": int(seq_checked),
        "seq_mismatches": int(seq_mismatches),
        **region,
    }


def save_parsed(parsed: Dict[str, object], path: Path) -> None:
    """Save arrays compressed and metadata as a JSON string in one NPZ."""
    path.parent.mkdir(parents=True, exist_ok=True)
    meta = {k: v for k, v in parsed.items() if not isinstance(v, np.ndarray)}
    arrays = {k: v for k, v in parsed.items() if isinstance(v, np.ndarray)}
    np.savez_compressed(
        path,
        meta_json=np.asarray(json.dumps(meta, default=lambda x: x.item() if isinstance(x, np.generic) else x)),
        **arrays,
    )


def load_parsed(path: Path) -> Dict[str, object]:
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta_json"].item()))
        out = dict(meta)
        for k in z.files:
            if k != "meta_json":
                out[k] = z[k]
    return out


def parse_indel_assay(zf, member: str, meta: pd.Series, chunksize: int = 50000) -> Dict[str, object]:
    """Summarise an indel assay by length change and binary functional outcome."""
    ref_len = len(str(meta.target_seq))
    delta_counts: Dict[int, int] = {}
    delta_functional: Dict[int, int] = {}
    total = 0
    functional = 0
    max_ins = 0
    max_del = 0
    for chunk in pd.read_csv(zf.open(member), usecols=["mutated_sequence", "DMS_score_bin"], chunksize=chunksize):
        for seq, y in zip(chunk["mutated_sequence"].astype(str), chunk["DMS_score_bin"]):
            if not np.isfinite(y) or y not in (0, 1):
                continue
            y = int(y)
            delta = len(seq) - ref_len
            total += 1
            functional += y
            delta_counts[delta] = delta_counts.get(delta, 0) + 1
            delta_functional[delta] = delta_functional.get(delta, 0) + y
            if delta > 0:
                max_ins = max(max_ins, delta)
            elif delta < 0:
                max_del = max(max_del, -delta)
    return {
        "DMS_id": str(meta.DMS_id),
        "ref_length": ref_len,
        "n_rows": total,
        "n_functional": functional,
        "functional_fraction": functional / total if total else np.nan,
        "delta_counts": {int(k): int(v) for k, v in sorted(delta_counts.items())},
        "delta_functional": {int(k): int(v) for k, v in sorted(delta_functional.items())},
        "max_insertion": int(max_ins),
        "max_deletion": int(max_del),
        "n_insertions": int(sum(v for k, v in delta_counts.items() if k > 0)),
        "n_deletions": int(sum(v for k, v in delta_counts.items() if k < 0)),
        "n_equal_length": int(delta_counts.get(0, 0)),
    }
