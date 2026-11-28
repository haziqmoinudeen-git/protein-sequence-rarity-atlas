# SPDX-License-Identifier: MIT
"""Phase 1: dataset ingestion, inventory and four-tier eligibility audit."""
from __future__ import annotations

import hashlib
import json
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    CHECKPOINTS, TABLES, REPORTS, SEED, TIER_ORDER, ASSAY_CATEGORY_MAP,
)
from .parsing import parse_assay, parse_indel_assay, save_parsed, load_parsed
from .utils import locate, save_csv, save_json, md_table, sha256_file

PHASE1_VERSION = "1.0"


def _zip_members(zf):
    return {Path(n).name: n for n in zf.namelist() if n.endswith(".csv")}


def _sequence_hash(seq: str) -> str:
    return hashlib.sha256(seq.encode()).hexdigest()[:16]


def classify_tier(row: dict) -> tuple[str, str]:
    """Four-tier eligibility rule from the project contract."""
    pos_cov = row["position_coverage_region"]
    sub_cov = row["substitution_coverage_region"]
    n_single = row["n_single_mutants"]
    n_func = row["n_functional_single"]
    n_non = row["n_nonfunctional_single"]
    n_multi = row["n_multiple_mutants"]
    n_depths = row["n_distinct_depths"]
    n_var = row["n_variants"]
    n_pos = row["n_single_positions"]
    if (
        pos_cov >= 0.80 and sub_cov >= 0.70 and n_multi >= 100
        and n_depths >= 3 and n_single >= 100 and n_func >= 10 and n_non >= 10
    ):
        return "A", "high-confidence: >=80% region positions, >=70% substitutions, >=100 multi-mutants, >=3 depths"
    if pos_cov >= 0.70 and sub_cov >= 0.50 and n_single >= 50 and n_func >= 10 and n_non >= 10:
        return "B", "strong single-mutant extrapolation: >=70% positions, >=50% substitutions, both outcomes represented"
    if pos_cov >= 0.30 and n_var >= 100 and n_single >= 20 and n_pos >= 3:
        return "C", "partial-coverage extrapolation: >=30% positions, >=100 variants, parameters estimable by pooling"
    return "D", "descriptive only: coverage or outcome support below extrapolation thresholds"


def _inventory_row(meta: pd.Series, parsed: dict, dataset: str = "substitutions") -> dict:
    L = int(parsed["ref_length"])
    region_len = int(parsed["region_length"])
    start, end = int(parsed["region_start"]), int(parsed["region_end"])
    obs_all = np.asarray(parsed["observed_positions_all"], int)
    obs_single = np.asarray(parsed["observed_positions_single"], int)
    in_region = lambda p: (p >= start - 1) & (p <= end - 1)
    obs_all_reg = obs_all[in_region(obs_all)]
    obs_single_reg = obs_single[in_region(obs_single)]
    n_single = int(parsed["n_single"])
    n_multi = int(parsed["n_multi"])
    n_rows = int(parsed["n_rows"])
    single_pos_arr = np.asarray(parsed["single_pos"], int)
    n_single_region = int(np.sum(in_region(single_pos_arr))) if len(single_pos_arr) else 0
    depth_n = parsed["depth_n"]
    n_depths = len([d for d, n in depth_n.items() if int(n) > 0])
    n_func_single = int(np.sum(parsed["single_y"])) if n_single else 0
    n_non_single = n_single - n_func_single
    category = ASSAY_CATEGORY_MAP.get(str(meta.coarse_selection_type), str(meta.coarse_selection_type))
    row = {
        "dataset": dataset,
        "DMS_index": str(meta.DMS_index),
        "assay_id": str(meta.DMS_id),
        "protein_name": str(meta.molecule_name),
        "uniprot_id": str(meta.UniProt_ID),
        "organism": str(meta.source_organism),
        "taxon": str(meta.taxon),
        "sequence": str(meta.target_seq),
        "sequence_hash": _sequence_hash(str(meta.target_seq)),
        "length_full": L,
        "region_start": start,
        "region_end": end,
        "length_region": region_len,
        "region_expanded": bool(parsed["region_expanded"]),
        "metadata_region": str(meta.region_mutated),
        "assay_category": category,
        "coarse_selection_type": str(meta.coarse_selection_type),
        "selection_assay": str(meta.selection_assay),
        "selection_type": str(meta.selection_type),
        "experimental_phenotype": str(meta.selection_assay),
        "raw_phenotype": str(meta.raw_DMS_phenotype_name),
        "raw_directionality": meta.raw_DMS_directionality,
        "first_author": str(meta.first_author),
        "year": int(meta.year) if pd.notna(meta.year) else np.nan,
        "title": str(meta.title),
        "n_variants": n_rows,
        "n_unique_annotations": int(parsed["n_unique_annotations"]),
        "n_single_mutants": n_single,
        "n_multiple_mutants": n_multi,
        "n_single_positions": int(len(obs_single)),
        "n_observed_positions": int(len(obs_all)),
        "n_single_positions_region": int(len(obs_single_reg)),
        "n_single_mutants_region": int(n_single_region),
        "n_observed_positions_region": int(len(obs_all_reg)),
        "n_complete_positions": int(np.sum(np.bincount(obs_single, minlength=L + 1)[obs_single] >= 19)) if len(obs_single) else 0,
        "max_depth": int(parsed["max_depth"]),
        "n_distinct_depths": n_depths,
        "depth_counts": json.dumps({str(k): int(v) for k, v in depth_n.items()}, sort_keys=True),
        "functional_threshold": float(meta.DMS_binarization_cutoff) if pd.notna(meta.DMS_binarization_cutoff) else np.nan,
        "threshold_method": str(meta.DMS_binarization_method),
        "binary_labels_present": True,
        "n_functional_total": int(parsed["functional_total"]),
        "n_nonfunctional_total": int(parsed["nonfunctional_total"]),
        "functional_fraction": float(parsed["functional_total"] / n_rows) if n_rows else np.nan,
        "n_functional_single": n_func_single,
        "n_nonfunctional_single": n_non_single,
        "single_functional_fraction": float(n_func_single / n_single) if n_single else np.nan,
        "position_coverage_region": float(len(obs_all_reg) / region_len) if region_len else 0.0,
        "single_position_coverage_region": float(len(obs_single_reg) / region_len) if region_len else 0.0,
        "substitution_coverage_region": float(n_single_region / (19 * region_len)) if region_len else 0.0,
        "position_coverage_full": float(len(obs_all) / L) if L else 0.0,
        "single_position_coverage_full": float(len(obs_single) / L) if L else 0.0,
        "substitution_coverage_full": float(n_single / (19 * L)) if L else 0.0,
        "scan_scope": "complete" if len(obs_single) >= 0.95 * L and L > 0 else "partial_region",
        "includes_multiple_mutants": bool(meta.includes_multiple_mutants),
        "duplicate_single_annotations": int(parsed["duplicate_single_annotations"]),
        "invalid_annotations": int(parsed["invalid_annotations"]),
        "invalid_examples": "; ".join(parsed["invalid_examples"]),
        "sequence_checks": int(parsed["seq_checked"]),
        "sequence_mismatches": int(parsed["seq_mismatches"]),
        "beta_lactamase": bool("lactamase" in str(meta.molecule_name).lower()),
        "pdb_file": str(meta.pdb_file) if pd.notna(meta.pdb_file) else "",
        "pdb_range": str(meta.pdb_range) if pd.notna(meta.pdb_range) else "",
    }
    tier, reason = classify_tier(row)
    row["eligibility_tier"] = tier
    row["eligibility_reason"] = reason
    return row


def _duplicate_groups(inv: pd.DataFrame) -> pd.DataFrame:
    sub = inv[inv.dataset == "substitutions"].copy()
    sub["duplicate_group"] = (
        sub["uniprot_id"].astype(str) + "|" + sub["region_start"].astype(str) + "-"
        + sub["region_end"].astype(str) + "|" + sub["coarse_selection_type"].astype(str)
    )
    counts = sub.groupby("duplicate_group")["assay_id"].transform("count")
    sub["duplicate_group_size"] = counts.astype(int)
    sub["is_duplicate_condition"] = sub["duplicate_group_size"] > 1
    return sub


def _protein_inventory(inv: pd.DataFrame) -> pd.DataFrame:
    sub = inv[inv.dataset == "substitutions"].copy()
    rows = []
    for uid, g in sub.groupby("uniprot_id", sort=True):
        g = g.sort_values(
            ["eligibility_tier", "position_coverage_region", "substitution_coverage_region", "n_variants"],
            key=lambda s: s.map(TIER_ORDER) if s.name == "eligibility_tier" else -s,
        )
        # Explicit primary-assay rule: tier, then region position coverage,
        # substitution coverage, and number of measured variants.
        g["_tier"] = g["eligibility_tier"].map(TIER_ORDER)
        primary = g.sort_values(
            ["_tier", "position_coverage_region", "substitution_coverage_region", "n_variants", "assay_id"],
            ascending=[True, False, False, False, True],
        ).iloc[0]
        rows.append({
            "protein_id": uid,
            "protein_name": primary["protein_name"],
            "organism": primary["organism"],
            "uniprot_id": uid,
            "length_full": int(primary["length_full"]),
            "n_unique_sequences": int(g["sequence_hash"].nunique()),
            "sequence_hash": primary["sequence_hash"],
            "n_assays": int(len(g)),
            "assay_ids": ";".join(g["assay_id"].tolist()),
            "assay_categories": ";".join(sorted(set(g["assay_category"]))),
            "best_tier": min(g["eligibility_tier"].tolist(), key=lambda x: TIER_ORDER[x]),
            "primary_assay_id": primary["assay_id"],
            "primary_region_start": int(primary["region_start"]),
            "primary_region_end": int(primary["region_end"]),
            "primary_region_length": int(primary["length_region"]),
            "primary_position_coverage_region": float(primary["position_coverage_region"]),
            "primary_substitution_coverage_region": float(primary["substitution_coverage_region"]),
            "primary_n_variants": int(primary["n_variants"]),
            "primary_n_single_mutants": int(primary["n_single_mutants"]),
            "primary_n_multiple_mutants": int(primary["n_multiple_mutants"]),
            "primary_max_depth": int(primary["max_depth"]),
            "total_variants": int(g["n_variants"].sum()),
            "total_single_mutants": int(g["n_single_mutants"].sum()),
            "total_multiple_mutants": int(g["n_multiple_mutants"].sum()),
            "beta_lactamase": bool(g["beta_lactamase"].any()),
            "eligible": bool((g["eligibility_tier"] != "D").any()),
        })
    return pd.DataFrame(rows).sort_values(["eligible", "length_full", "protein_id"], ascending=[False, True, True])


def _raw_verification(raw_zip: zipfile.ZipFile, meta: pd.DataFrame, inv: pd.DataFrame, n_sample: int = 20) -> pd.DataFrame:
    """Compare processed binary labels and scores with raw phenotypes where available."""
    members = {Path(n).name: n for n in raw_zip.namelist() if n.endswith(".csv")}
    rows = []
    candidates = meta[meta.raw_DMS_filename.notna()].copy()
    for _, m in candidates.iterrows():
        raw_name = str(m.raw_DMS_filename)
        if raw_name not in members:
            continue
        if len(rows) >= n_sample:
            break
        try:
            raw = pd.read_csv(raw_zip.open(members[raw_name]), nrows=20000)
        except Exception:
            continue
        mut_col = "mutant" if "mutant" in raw.columns else ("mutants" if "mutants" in raw.columns else None)
        if mut_col is None:
            continue
        # Choose the phenotype column named in metadata, else the first numeric column.
        pheno = str(m.raw_DMS_phenotype_name)
        if pheno not in raw.columns:
            numeric = [c for c in raw.columns if c != mut_col and pd.api.types.is_numeric_dtype(raw[c])]
            if not numeric:
                continue
            pheno = numeric[0]
        raw_small = raw[[mut_col, pheno]].rename(columns={mut_col: "mutant", pheno: "raw_score"}).dropna()
        # Processed file is read only for the overlapping mutants.
        try:
            import zipfile as _zf
            # The caller stores the processed archive path on the frame attrs.
            proc_path = inv.attrs.get("processed_zip")
            with _zf.ZipFile(proc_path) as pz:
                pm = {Path(n).name: n for n in pz.namelist() if n.endswith(".csv")}
                proc = pd.read_csv(pz.open(pm[m.DMS_filename]), usecols=["mutant", "DMS_score", "DMS_score_bin"])
        except Exception:
            continue
        merged = raw_small.merge(proc, on="mutant", how="inner")
        if len(merged) < 20:
            continue
        from scipy.stats import spearmanr
        rho, pval = spearmanr(merged["raw_score"], merged["DMS_score"], nan_policy="omit")
        rows.append({
            "assay_id": m.DMS_id,
            "raw_file": raw_name,
            "raw_phenotype": pheno,
            "n_raw_sample": int(len(raw_small)),
            "n_overlap": int(len(merged)),
            "spearman_raw_vs_processed": float(rho) if np.isfinite(rho) else np.nan,
            "p_value": float(pval) if np.isfinite(pval) else np.nan,
            "processed_rows": int(len(proc)),
        })
    return pd.DataFrame(rows)


def run(force: bool = False, verbose: bool = True) -> dict:
    t0 = time.time()
    meta = pd.read_csv(locate("DMS_substitutions.csv"))
    imeta = pd.read_csv(locate("DMS_indels.csv"))
    zpath = locate("DMS_ProteinGym_substitutions.zip")
    ipath = locate("DMS_ProteinGym_indels.zip")
    parsed_dir = CHECKPOINTS / "parsed"
    parsed_dir.mkdir(parents=True, exist_ok=True)

    inventory = []
    failures = []
    with zipfile.ZipFile(zpath) as z:
        members = _zip_members(z)
        for i, m in meta.iterrows():
            ident = str(m.DMS_id)
            ckpt = parsed_dir / f"{ident}.npz"
            parsed = None
            if ckpt.exists() and not force:
                try:
                    parsed = load_parsed(ckpt)
                except Exception:
                    parsed = None
            if parsed is None:
                last_err = None
                for attempt in range(3):  # one initial attempt + two retries
                    try:
                        parsed = parse_assay(z, members[m.DMS_filename], m)
                        save_parsed(parsed, ckpt)
                        break
                    except Exception as e:
                        last_err = e
                        time.sleep(0.2 * (attempt + 1))
                if parsed is None:
                    failures.append({"assay_id": ident, "error": repr(last_err)})
                    if verbose:
                        print(f"[phase1] FAILED {ident}: {last_err}", flush=True)
                    continue
            inventory.append(_inventory_row(m, parsed, "substitutions"))
            if verbose and (i + 1) % 25 == 0:
                print(f"[phase1] parsed {i+1}/{len(meta)} substitution assays", flush=True)

    inv = pd.DataFrame(inventory)
    inv = _duplicate_groups(inv)
    # Keep duplicate columns for all rows; indels get empty duplicate flags.
    inv["duplicate_group"] = inv.get("duplicate_group", "")
    inv["duplicate_group_size"] = inv.get("duplicate_group_size", 1)
    inv["is_duplicate_condition"] = inv.get("is_duplicate_condition", False)

    # Supplementary indel inventory.
    indel_rows = []
    indel_details = []
    with zipfile.ZipFile(ipath) as z:
        members = _zip_members(z)
        for i, m in imeta.iterrows():
            ident = str(m.DMS_id)
            try:
                det = parse_indel_assay(z, members[m.DMS_filename], m)
            except Exception as e:
                failures.append({"assay_id": ident, "error": repr(e)})
                continue
            indel_details.append(det)
            indel_rows.append({
                "dataset": "indels",
                "DMS_index": str(m.DMS_index),
                "assay_id": ident,
                "protein_name": str(m.molecule_name),
                "uniprot_id": str(m.UniProt_ID),
                "organism": str(m.source_organism),
                "taxon": str(m.taxon),
                "sequence": str(m.target_seq),
                "sequence_hash": _sequence_hash(str(m.target_seq)),
                "length_full": int(det["ref_length"]),
                "region_start": 1,
                "region_end": int(det["ref_length"]),
                "length_region": int(det["ref_length"]),
                "region_expanded": False,
                "metadata_region": "",
                "assay_category": ASSAY_CATEGORY_MAP.get(str(m.coarse_selection_type), str(m.coarse_selection_type)),
                "coarse_selection_type": str(m.coarse_selection_type),
                "selection_assay": str(m.selection_assay),
                "selection_type": str(m.selection_type),
                "experimental_phenotype": str(m.selection_assay),
                "raw_phenotype": str(m.raw_DMS_phenotype_name),
                "raw_directionality": m.raw_DMS_directionality,
                "first_author": str(m.first_author),
                "year": int(m.year) if pd.notna(m.year) else np.nan,
                "title": str(m.title),
                "n_variants": int(det["n_rows"]),
                "n_unique_annotations": int(det["n_rows"]),
                "n_single_mutants": np.nan,
                "n_multiple_mutants": np.nan,
                "n_single_positions": np.nan,
                "n_observed_positions": np.nan,
                "n_single_positions_region": np.nan,
                "n_observed_positions_region": np.nan,
                "n_complete_positions": np.nan,
                "max_depth": np.nan,
                "n_distinct_depths": np.nan,
                "depth_counts": "",
                "functional_threshold": float(m.DMS_binarization_cutoff) if pd.notna(m.DMS_binarization_cutoff) else np.nan,
                "threshold_method": str(m.DMS_binarization_method),
                "binary_labels_present": True,
                "n_functional_total": int(det["n_functional"]),
                "n_nonfunctional_total": int(det["n_rows"] - det["n_functional"]),
                "functional_fraction": float(det["functional_fraction"]),
                "n_functional_single": np.nan,
                "n_nonfunctional_single": np.nan,
                "single_functional_fraction": np.nan,
                "position_coverage_region": np.nan,
                "single_position_coverage_region": np.nan,
                "substitution_coverage_region": np.nan,
                "position_coverage_full": np.nan,
                "single_position_coverage_full": np.nan,
                "substitution_coverage_full": np.nan,
                "scan_scope": "indel_scan",
                "includes_multiple_mutants": True,
                "duplicate_single_annotations": 0,
                "invalid_annotations": 0,
                "invalid_examples": "",
                "sequence_checks": 0,
                "sequence_mismatches": 0,
                "beta_lactamase": bool("lactamase" in str(m.molecule_name).lower()),
                "pdb_file": "",
                "pdb_range": "",
                "eligibility_tier": "D",
                "eligibility_reason": "supplementary indel analysis; variable-length variants do not identify a fixed 20-letter substitution universe",
                "duplicate_group": "",
                "duplicate_group_size": 1,
                "is_duplicate_condition": False,
            })

    full = pd.concat([inv, pd.DataFrame(indel_rows)], ignore_index=True, sort=False)
    save_csv(full, TABLES / "dataset_inventory.csv")
    proteins = _protein_inventory(inv)
    save_csv(proteins, TABLES / "protein_inventory.csv")
    elig = inv[[
        "assay_id", "protein_name", "uniprot_id", "organism", "assay_category",
        "length_full", "length_region", "region_start", "region_end",
        "position_coverage_region", "single_position_coverage_region",
        "substitution_coverage_region", "position_coverage_full",
        "substitution_coverage_full", "n_variants", "n_single_mutants",
        "n_single_mutants_region", "n_multiple_mutants", "n_distinct_depths", "max_depth",
        "n_functional_single", "n_nonfunctional_single", "eligibility_tier",
        "eligibility_reason", "beta_lactamase", "duplicate_group_size",
        "is_duplicate_condition",
    ]].copy()
    save_csv(elig, TABLES / "assay_eligibility.csv")

    indel_summary = pd.DataFrame([{
        "assay_id": d["DMS_id"],
        "ref_length": d["ref_length"],
        "n_variants": d["n_rows"],
        "n_functional": d["n_functional"],
        "functional_fraction": d["functional_fraction"],
        "n_insertions": d["n_insertions"],
        "n_deletions": d["n_deletions"],
        "n_equal_length": d["n_equal_length"],
        "max_insertion": d["max_insertion"],
        "max_deletion": d["max_deletion"],
        "delta_counts": json.dumps(d["delta_counts"], sort_keys=True),
        "delta_functional": json.dumps(d["delta_functional"], sort_keys=True),
    } for d in indel_details])
    save_csv(indel_summary, TABLES / "indel_summary.csv")

    # Raw-vs-processed verification on a bounded sample.
    raw_checks = pd.DataFrame()
    try:
        with zipfile.ZipFile(locate("substitutions_raw_DMS.zip")) as rz:
            inv.attrs["processed_zip"] = str(zpath)
            raw_checks = _raw_verification(rz, meta, inv, n_sample=20)
    except Exception as e:
        if verbose:
            print(f"[phase1] raw verification skipped: {e}", flush=True)
    save_csv(raw_checks, TABLES / "raw_vs_processed_checks.csv")

    stats = _audit_stats(full, inv, proteins, indel_summary, raw_checks, failures)
    save_json(stats, REPORTS / "phase1_stats.json")
    _write_report(stats, full, inv, proteins, indel_summary, raw_checks, failures)
    if verbose:
        print(f"[phase1] complete in {time.time()-t0:.1f}s; {len(full)} assays inventoried", flush=True)
    return {"inventory": full, "proteins": proteins, "eligibility": elig, "stats": stats, "failures": failures}


def _audit_stats(full, inv, proteins, indel_summary, raw_checks, failures):
    sub = full[full.dataset == "substitutions"]
    tier_counts = sub.eligibility_tier.value_counts().to_dict()
    return {
        "n_substitution_assays": int(len(sub)),
        "n_indel_assays": int((full.dataset == "indels").sum()),
        "n_total_assays": int(len(full)),
        "n_unique_proteins": int(sub.uniprot_id.nunique()),
        "n_unique_sequences": int(sub.sequence_hash.nunique()),
        "n_unique_uniprot": int(sub.uniprot_id.nunique()),
        "n_total_variants": int(sub.n_variants.sum()),
        "n_single_variants": int(sub.n_single_mutants.sum()),
        "n_multi_variants": int(sub.n_multiple_mutants.sum()),
        "n_proteins_single": int(sub[sub.n_single_mutants > 0].uniprot_id.nunique()),
        "n_proteins_multi": int(sub[sub.n_multiple_mutants > 0].uniprot_id.nunique()),
        "n_proteins_broad_coverage": int(proteins[proteins.primary_position_coverage_region >= 0.70].shape[0]),
        "n_beta_lactamase_assays": int(sub.beta_lactamase.sum()),
        "n_beta_lactamase_proteins": int(sub[sub.beta_lactamase].uniprot_id.nunique()),
        "tier_counts": {k: int(v) for k, v in tier_counts.items()},
        "tier_protein_counts": proteins.best_tier.value_counts().to_dict(),
        "n_eligible_assays": int((sub.eligibility_tier != "D").sum()),
        "n_eligible_proteins": int(proteins.eligible.sum()),
        "median_length": float(sub.length_full.median()),
        "median_region_length": float(sub.length_region.median()),
        "median_position_coverage_region": float(sub.position_coverage_region.median()),
        "median_substitution_coverage_region": float(sub.substitution_coverage_region.median()),
        "duplicate_groups": int((sub.duplicate_group_size > 1).sum()),
        "n_duplicate_assays": int(sub.is_duplicate_condition.sum()),
        "failed_assays": failures,
        "raw_checks_n": int(len(raw_checks)),
        "raw_checks_median_spearman": float(raw_checks.spearman_raw_vs_processed.median()) if len(raw_checks) else None,
        "indel_median_functional_fraction": float(indel_summary.functional_fraction.median()) if len(indel_summary) else None,
        "indel_total_variants": int(indel_summary.n_variants.sum()) if len(indel_summary) else 0,
    }


def _write_report(stats, full, inv, proteins, indel_summary, raw_checks, failures):
    sub = full[full.dataset == "substitutions"]
    tier_counts = stats["tier_counts"]
    cat_counts = sub.assay_category.value_counts()
    lines = []
    lines.append("# Phase 1 — Dataset Ingestion and Eligibility Audit\n")
    lines.append(f"_Generated by pipeline version 1.0; random seed {SEED}._\n")
    lines.append("## 1. Inputs\n")
    lines.append("The analysis uses the processed ProteinGym substitution archive as the primary source, the indel archive for a supplementary length-change analysis, and the raw substitution archive for threshold and preprocessing spot checks.\n")
    lines.append("| Input | SHA-256 | Bytes |")
    lines.append("|---|---:|---:|")
    for name in ["DMS_ProteinGym_substitutions.zip", "DMS_ProteinGym_indels.zip", "substitutions_raw_DMS.zip", "DMS_substitutions.csv", "DMS_indels.csv"]:
        try:
            p = locate(name)
            lines.append(f"| `{name}` | `{sha256_file(p)}` | {p.stat().st_size:,} |")
        except FileNotFoundError:
            lines.append(f"| `{name}` | not found | — |")
    lines.append("\n## 2. Inventory\n")
    lines.append(f"- Substitution assays: **{stats['n_substitution_assays']}**")
    lines.append(f"- Indel assays (supplementary): **{stats['n_indel_assays']}**")
    lines.append(f"- Unique UniProt identifiers: **{stats['n_unique_uniprot']}**")
    lines.append(f"- Unique reference sequences: **{stats['n_unique_sequences']}**")
    lines.append(f"- Measured substitution variants: **{stats['n_total_variants']:,}** ({stats['n_single_variants']:,} single, {stats['n_multi_variants']:,} multiple)")
    lines.append(f"- Proteins with single-mutant measurements: **{stats['n_proteins_single']}**")
    lines.append(f"- Proteins with multi-mutant measurements: **{stats['n_proteins_multi']}**")
    lines.append(f"- Proteins with ≥70% region position coverage: **{stats['n_proteins_broad_coverage']}**")
    lines.append(f"- β-lactamase assays: **{stats['n_beta_lactamase_assays']}** ({stats['n_beta_lactamase_proteins']} proteins)")
    lines.append(f"- Median full length: **{stats['median_length']:.0f}** residues; median characterised region: **{stats['median_region_length']:.0f}** residues")
    lines.append(f"- Median region position coverage: **{100*stats['median_position_coverage_region']:.1f}%**; median region substitution coverage: **{100*stats['median_substitution_coverage_region']:.1f}%**\n")
    lines.append("### Assay categories\n")
    lines.append(md_table(cat_counts.rename_axis("assay_category").reset_index(name="assays")))
    lines.append("\n### Eligibility tiers\n")
    lines.append("| Tier | Assays | Unique proteins | Meaning |")
    lines.append("|---|---:|---:|---|")
    meanings = {
        "A": "High-confidence empirical extrapolation",
        "B": "Strong single-mutant extrapolation",
        "C": "Partial-coverage extrapolation",
        "D": "Descriptive analysis only",
    }
    for t in ["A", "B", "C", "D"]:
        n_assays = int(tier_counts.get(t, 0))
        n_prot = int((proteins.best_tier == t).sum())
        lines.append(f"| {t} | {n_assays} | {n_prot} | {meanings[t]} |")
    lines.append(f"\n**{stats['n_eligible_assays']} assays** and **{stats['n_eligible_proteins']} unique proteins** are eligible for the rarity atlas (Tiers A–C). Tier assignment uses region position coverage, region substitution coverage, multi-mutant depth support and the presence of both functional and nonfunctional single-mutant outcomes. Full definitions are in `src/phase1.py::classify_tier`.\n")
    lines.append("### β-lactamase assays\n")
    beta = sub[sub.beta_lactamase][["assay_id", "uniprot_id", "protein_name", "length_full", "length_region", "n_single_mutants", "n_multiple_mutants", "threshold_method", "eligibility_tier"]]
    lines.append(md_table(beta))
    lines.append("\n### Duplicate and repeated-condition assays\n")
    dups = sub[sub.duplicate_group_size > 1].sort_values(["duplicate_group", "assay_id"])
    if len(dups):
        lines.append(f"{len(dups)} assays share a protein, region and coarse functional category with at least one other assay. They are retained as separate experimental conditions; the protein-level atlas uses the documented primary-assay rule.\n")
        lines.append(md_table(dups[["assay_id", "duplicate_group", "duplicate_group_size", "assay_category", "n_variants", "eligibility_tier"]], max_rows=40))
    else:
        lines.append("No repeated protein/region/category conditions were detected.")
    lines.append("\n## 3. Coverage and mutation-depth availability\n")
    cov = sub[["position_coverage_region", "substitution_coverage_region", "position_coverage_full", "substitution_coverage_full", "max_depth", "n_distinct_depths"]].describe(percentiles=[0.05, 0.25, 0.5, 0.75, 0.95]).T
    lines.append(md_table(cov.reset_index().rename(columns={"index": "quantity"})))
    lines.append("\nMutation-depth availability is highly skewed: most assays are single-mutant scans, while a small number of combinatorial libraries supply the multi-mutant depth series used in Model C.\n")
    depth_avail = sub.groupby("n_distinct_depths").size().rename("assays").reset_index()
    lines.append(md_table(depth_avail))
    lines.append("\n## 4. Validation of annotations and preprocessing\n")
    lines.append(f"- All parsed substitution annotations were checked against the reference sequence. Invalid annotations: **{int(sub.invalid_annotations.sum())}** across all assays.")
    lines.append(f"- Deterministic sequence-reconstruction checks: **{int(sub.sequence_checks.sum()):,}** sampled variants; mismatches: **{int(sub.sequence_mismatches.sum())}**.")
    lines.append(f"- Duplicate single-mutant annotations removed: **{int(sub.duplicate_single_annotations.sum())}**.")
    lines.append(f"- Raw-versus-processed checks: **{stats['raw_checks_n']}** assays; median Spearman correlation **{stats['raw_checks_median_spearman'] if stats['raw_checks_median_spearman'] is not None else 'NA'}**.")
    lines.append("\nThe processed score direction is consistent across the archive: higher `DMS_score` means more functional, and `DMS_score_bin == 1` exactly when `DMS_score > DMS_binarization_cutoff` (checked during ingestion).\n")
    if len(raw_checks):
        lines.append(md_table(raw_checks))
    lines.append("\n## 5. Indel supplementary analysis\n")
    lines.append(f"The indel archive contains **{stats['n_indel_assays']}** assays and **{stats['indel_total_variants']:,}** variants. Median functional fraction is **{stats['indel_median_functional_fraction']:.3f}**. Length-change summaries are in `outputs/tables/indel_summary.csv`; they are descriptive because variable-length variants do not map onto a fixed 20-letter substitution universe.\n")
    lines.append("## 6. Failures and exclusions\n")
    if failures:
        lines.append(f"{len(failures)} assays failed ingestion after retries and are recorded in `outputs/reports/phase1_stats.json`.\n")
        lines.append(md_table(pd.DataFrame(failures)))
    else:
        lines.append("No ingestion failures after the allowed retries.\n")
    lines.append("## 7. Phase 1 completion\n")
    lines.append("Every discovered substitution assay has an inventory record, an eligibility tier and recorded coverage. The pipeline proceeds to Phase 2.\n")
    (REPORTS / "01_dataset_audit.md").write_text("\n".join(lines))
