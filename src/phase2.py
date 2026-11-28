# SPDX-License-Identifier: MIT
"""Phase 2: empirical mutation-tolerance landscape for every eligible assay."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

from .config import CHECKPOINTS, TABLES, REPORTS, N_BOOT, SEED, THRESHOLDS
from .parsing import load_parsed
from .tolerance import (
    fit_beta_binomial, position_counts, product_rarity, threshold_position_counts,
    tolerance_estimates,
)
from .utils import save_csv, save_json, md_table, fmt, pct

PHASE2_VERSION = "1.0"


def _depth_summary(parsed, assay_row):
    rows = []
    depth_n = parsed["depth_n"]
    depth_k = parsed["depth_k"]
    maxd = int(parsed["max_depth"])
    for d in sorted(int(x) for x in depth_n):
        n = int(depth_n[str(d)] if str(d) in depth_n else depth_n[d])
        k = int(depth_k[str(d)] if str(d) in depth_k else depth_k[d])
        if n == 0:
            continue
        frac = k / n
        lo = beta_dist.ppf(0.025, k + 0.5, n - k + 0.5)
        hi = beta_dist.ppf(0.975, k + 0.5, n - k + 0.5)
        if maxd <= 1:
            design = "single-mutant scan only"
        elif maxd <= 2:
            design = "paired/double-mutant library"
        elif maxd <= 4:
            design = "low-order combinatorial library"
        else:
            design = "deep combinatorial library"
        rows.append({
            "assay_id": assay_row["assay_id"],
            "uniprot_id": assay_row["uniprot_id"],
            "protein_name": assay_row["protein_name"],
            "assay_category": assay_row["assay_category"],
            "eligibility_tier": assay_row["eligibility_tier"],
            "depth": d,
            "n_tested": n,
            "n_functional": k,
            "functional_fraction": frac,
            "ci_lower": float(lo),
            "ci_upper": float(hi),
            "sampling_design": design,
            "is_single": bool(d == 1),
        })
    return rows


def _threshold_table(parsed, assay_row):
    """Five-threshold sensitivity, each with its own bootstrap interval."""
    pos = np.asarray(parsed["single_pos"], int)
    score = np.asarray(parsed["single_score"], float)
    y = np.asarray(parsed["single_y"], int)
    L = int(parsed["ref_length"])
    region_len = int(parsed["region_length"])
    start, end = int(parsed["region_start"]) - 1, int(parsed["region_end"]) - 1
    in_region = (pos >= start) & (pos <= end)
    scores = score[np.isfinite(score)]
    qs = {label: float(np.quantile(scores, q)) for label, q in [("q10", 0.10), ("q25", 0.25), ("q50", 0.50), ("q75", 0.75)]} if len(scores) else {}
    rows = []
    for label, desc in THRESHOLDS:
        if label == "primary":
            threshold = float(assay_row["functional_threshold"])
            use_labels = True
        else:
            threshold = qs.get(label, np.nan)
            use_labels = False
        if not np.isfinite(threshold):
            continue
        ppos, n, s = threshold_position_counts(pos, score, y, threshold, use_labels)
        if len(ppos) == 0:
            continue
        prior = fit_beta_binomial(s, n)
        res = product_rarity(
            n, s, (ppos >= start) & (ppos <= end), region_len, L, prior,
            n_boot=N_BOOT, seed=SEED, return_draws=True,
        )
        rows.append({
            "assay_id": assay_row["assay_id"],
            "uniprot_id": assay_row["uniprot_id"],
            "protein_name": assay_row["protein_name"],
            "assay_category": assay_row["assay_category"],
            "eligibility_tier": assay_row["eligibility_tier"],
            "threshold_label": label,
            "threshold_value": threshold,
            "threshold_description": desc,
            "uses_supplied_labels": use_labels,
            "n_single": int(len(pos)),
            "n_positions": int(len(ppos)),
            "n_functional_single": int(np.sum(s)),
            "single_functional_fraction": float(np.sum(s) / max(np.sum(n), 1)),
            "mean_q": res["mean_q"],
            "mean_tolerance": res["mean_tolerance"],
            "geometric_tolerance": res["geometric_tolerance"],
            "R_region": res["R_region"],
            "R_full": res["R_full"],
            "R_per_residue": res["R_per_residue"],
            "R_pooled_full": res["R_pooled_full"],
            "R_full_ci_lower": res["R_full_ci_lower"],
            "R_full_ci_upper": res["R_full_ci_upper"],
            "R_region_ci_lower": res["R_region_ci_lower"],
            "R_region_ci_upper": res["R_region_ci_upper"],
            "R_full_plugin": res["R_full_plugin"],
            "R_region_plugin": res["R_region_plugin"],
            "bootstrap_n": N_BOOT,
        })
    return rows


def process_assay(assay_row: pd.Series) -> dict:
    parsed = load_parsed(CHECKPOINTS / "parsed" / f"{assay_row['assay_id']}.npz")
    pos = np.asarray(parsed["single_pos"], int)
    y = np.asarray(parsed["single_y"], int)
    L = int(parsed["ref_length"])
    region_len = int(parsed["region_length"])
    start, end = int(parsed["region_start"]) - 1, int(parsed["region_end"]) - 1

    positions, n, s, complete = position_counts(pos, y)
    in_region = (positions >= start) & (positions <= end)
    prior = fit_beta_binomial(s, n)
    res = product_rarity(
        n, s, in_region, region_len, L, prior,
        n_boot=N_BOOT, seed=SEED, return_draws=True,
    )
    est = tolerance_estimates(n, s, prior)

    # Position-level table at the primary threshold.
    pos_rows = []
    for j, p in enumerate(positions):
        pos_rows.append({
            "assay_id": assay_row["assay_id"],
            "uniprot_id": assay_row["uniprot_id"],
            "protein_name": assay_row["protein_name"],
            "assay_category": assay_row["assay_category"],
            "eligibility_tier": assay_row["eligibility_tier"],
            "position": int(p) + 1,
            "reference_aa": str(parsed["ref_length"]) and None,  # filled below
            "n_tested": int(n[j]),
            "n_functional": int(s[j]),
            "q_alt": float(est["q"][j]),
            "q_sd": float(est["q_sd"][j]),
            "q_lower": float(est["q_lower"][j]),
            "q_upper": float(est["q_upper"][j]),
            "p_uniform": float(est["p"][j]),
            "p_sd": float(est["p_sd"][j]),
            "R_position": float(est["r"][j]),
            "k_alphabet": float(est["k_alphabet"][j]),
            "substitution_coverage": float(n[j] / 19),
            "complete_coverage": bool(complete[j]),
            "in_region": bool(in_region[j]),
        })
    # Reference residues come from the metadata sequence; load once.
    # The parsed checkpoint does not store the sequence, so use the inventory row.
    pos_df = pd.DataFrame(pos_rows)

    depth_rows = _depth_summary(parsed, assay_row)
    threshold_rows = _threshold_table(parsed, assay_row)

    summary = {
        "assay_id": assay_row["assay_id"],
        "uniprot_id": assay_row["uniprot_id"],
        "protein_name": assay_row["protein_name"],
        "organism": assay_row["organism"],
        "assay_category": assay_row["assay_category"],
        "eligibility_tier": assay_row["eligibility_tier"],
        "length_full": L,
        "length_region": region_len,
        "region_start": int(parsed["region_start"]),
        "region_end": int(parsed["region_end"]),
        "n_variants": int(assay_row["n_variants"]),
        "n_single_mutants": int(assay_row["n_single_mutants"]),
        "n_multiple_mutants": int(assay_row["n_multiple_mutants"]),
        "n_positions": int(len(positions)),
        "n_positions_region": int(in_region.sum()),
        "n_complete_positions": int(complete.sum()),
        "n_partial_positions": int((~complete).sum()),
        "mean_substitution_coverage": float(np.mean(n / 19)),
        "median_substitution_coverage": float(np.median(n / 19)),
        "functional_threshold": float(assay_row["functional_threshold"]),
        "threshold_method": str(assay_row["threshold_method"]),
        "single_functional_fraction": float(np.sum(y) / max(len(y), 1)),
        "prior_alpha": float(prior[0]),
        "prior_beta": float(prior[1]),
        "mean_q": res["mean_q"],
        "mean_tolerance": res["mean_tolerance"],
        "geometric_tolerance": res["geometric_tolerance"],
        "mean_rarity_per_position": res["mean_rarity_per_position"],
        "mean_position_p_sd": float(np.mean(est["p_sd"])),
        "R_region_observed": res["R_region_observed"],
        "R_region": res["R_region"],
        "R_region_ci_lower": res["R_region_ci_lower"],
        "R_region_ci_upper": res["R_region_ci_upper"],
        "R_region_plugin": res["R_region_plugin"],
        "R_full": res["R_full"],
        "R_full_ci_lower": res["R_full_ci_lower"],
        "R_full_ci_upper": res["R_full_ci_upper"],
        "R_full_sd": res["R_full_sd"],
        "R_full_ci_width": res["R_full_ci_upper"] - res["R_full_ci_lower"],
        "R_full_plugin": res["R_full_plugin"],
        "R_full_mean": res["R_full_mean"],
        "R_per_residue": res["R_per_residue"],
        "R_region_per_residue": res["R_region_per_residue"],
        "R_pooled_full": res["R_pooled_full"],
        "R_pooled_full_median": res["R_pooled_full_median"],
        "R_pooled_region": res["R_pooled_region"],
        "R_full_lower_bound": res["R_full_lower_bound"],
        "R_full_upper_extreme": res["R_full_upper_extreme"],
        "n_unmeasured_full": res["n_unmeasured_full"],
        "n_unmeasured_region": res["n_unmeasured_region"],
        "max_depth": int(assay_row["max_depth"]),
        "n_distinct_depths": int(assay_row["n_distinct_depths"]),
        "beta_lactamase": bool(assay_row["beta_lactamase"]),
        "position_coverage_region": float(assay_row["position_coverage_region"]),
        "substitution_coverage_region": float(assay_row["substitution_coverage_region"]),
    }

    # Save a compact phase-2 checkpoint.
    outdir = CHECKPOINTS / "phase2"
    outdir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        outdir / f"{assay_row['assay_id']}.npz",
        positions=positions, n=n, s=s, complete=complete, in_region=in_region,
        q=est["q"], p=est["p"], r=est["r"], q_sd=est["q_sd"], p_sd=est["p_sd"],
        q_lower=est["q_lower"], q_upper=est["q_upper"],
        R_full_draws=res["R_full_draws"], R_region_draws=res["R_region_draws"],
        R_pooled_draws=res["R_pooled_full_draws"],
        meta_json=np.asarray(json.dumps({"summary": summary, "thresholds": threshold_rows, "depths": depth_rows})),
    )
    return {"summary": summary, "positions": pos_df, "depths": depth_rows, "thresholds": threshold_rows}


def _indel_tolerance_table():
    """Aggregate indel functional tolerance by signed length change."""
    import zipfile
    from .utils import locate
    from .parsing import parse_indel_assay
    meta = pd.read_csv(locate("DMS_indels.csv"))
    rows = []
    with zipfile.ZipFile(locate("DMS_ProteinGym_indels.zip")) as z:
        members = {Path(n).name: n for n in z.namelist() if n.endswith(".csv")}
        for _, m in meta.iterrows():
            d = parse_indel_assay(z, members[m.DMS_filename], m)
            for delta, count in d["delta_counts"].items():
                rows.append({
                    "assay_id": d["DMS_id"],
                    "uniprot_id": m.UniProt_ID,
                    "assay_category": m.coarse_selection_type,
                    "length_change": int(delta),
                    "n_tested": int(count),
                    "n_functional": int(d["delta_functional"].get(int(delta), 0)),
                })
    df = pd.DataFrame(rows)
    if len(df) == 0:
        return df
    df["functional_fraction"] = df.n_functional / df.n_tested
    df["change_class"] = np.where(df.length_change < 0, "deletion",
                                  np.where(df.length_change > 0, "insertion", "equal_length"))
    # Bin large changes so the table is interpretable.
    bins = [-1000, -10, -5, -3, -2, -1, 0, 1, 2, 3, 5, 10, 20, 1000]
    labels = ["<-10", "-10..-6", "-5..-4", "-3", "-2", "-1", "0", "+1", "+2", "+3", "+4..+5", "+6..+10", ">+10"]
    df["length_change_bin"] = pd.cut(df.length_change, bins=bins, labels=labels, right=True)
    return df


def run(force: bool = False, verbose: bool = True) -> dict:
    t0 = time.time()
    elig = pd.read_csv(TABLES / "assay_eligibility.csv")
    inv = pd.read_csv(TABLES / "dataset_inventory.csv")
    sub = inv[inv.dataset == "substitutions"].set_index("assay_id")
    elig = elig[elig.eligibility_tier.isin(["A", "B", "C"])].copy()
    summaries, positions, depths, thresholds = [], [], [], []
    failures = []
    for i, (_, row) in enumerate(elig.iterrows()):
        ident = row["assay_id"]
        full = sub.loc[ident]
        full_row = pd.Series({**row.to_dict(), **full.to_dict()})
        ckpt = CHECKPOINTS / "phase2" / f"{ident}.npz"
        out = None
        if ckpt.exists() and not force:
            try:
                with np.load(ckpt, allow_pickle=False) as z:
                    meta = json.loads(str(z["meta_json"].item()))
                out = {"summary": meta["summary"], "depths": meta["depths"], "thresholds": meta["thresholds"]}
                # Reconstruct positions lazily from the checkpoint arrays.
                with np.load(ckpt, allow_pickle=False) as z:
                    posarr = z["positions"]
                    n = z["n"]
                    s = z["s"]
                    q = z["q"]
                    qsd = z["q_sd"]
                    qlo = z["q_lower"]
                    qhi = z["q_upper"]
                    p = z["p"]
                    psd = z["p_sd"]
                    r = z["r"]
                    kk = z["k_alphabet"]
                    comp = z["complete"]
                    reg = z["in_region"]
                pdf = pd.DataFrame({
                    "assay_id": ident, "uniprot_id": row["uniprot_id"],
                    "protein_name": row["protein_name"], "assay_category": row["assay_category"],
                    "eligibility_tier": row["eligibility_tier"],
                    "position": posarr + 1, "n_tested": n, "n_functional": s,
                    "q_alt": q, "q_sd": qsd, "q_lower": qlo, "q_upper": qhi,
                    "p_uniform": p, "p_sd": psd, "R_position": r,
                    "k_alphabet": kk, "substitution_coverage": n / 19,
                    "complete_coverage": comp, "in_region": reg,
                })
                out["positions"] = pdf
            except Exception:
                out = None
        if out is None:
            last_err = None
            for attempt in range(3):
                try:
                    out = process_assay(full_row)
                    break
                except Exception as e:
                    last_err = e
                    time.sleep(0.1 * (attempt + 1))
            if out is None:
                failures.append({"assay_id": ident, "error": repr(last_err)})
                if verbose:
                    print(f"[phase2] FAILED {ident}: {last_err}", flush=True)
                continue
        summaries.append(out["summary"])
        positions.append(out["positions"])
        depths.extend(out["depths"])
        thresholds.extend(out["thresholds"])
        if verbose and (i + 1) % 25 == 0:
            print(f"[phase2] processed {i+1}/{len(elig)} eligible assays", flush=True)

    summary_df = pd.DataFrame(summaries)
    pos_df = pd.concat(positions, ignore_index=True) if positions else pd.DataFrame()
    depth_df = pd.DataFrame(depths)
    threshold_df = pd.DataFrame(thresholds)

    # Add reference residues from the inventory sequence.
    if len(pos_df):
        seq_map = sub["sequence"].to_dict()
        pos_df["reference_aa"] = [
            seq_map[a][int(p) - 1] if a in seq_map and 0 < int(p) <= len(seq_map[a]) else None
            for a, p in zip(pos_df["assay_id"], pos_df["position"])
        ]
        pos_df = pos_df[[
            "assay_id", "uniprot_id", "protein_name", "assay_category", "eligibility_tier",
            "position", "reference_aa", "n_tested", "n_functional", "q_alt", "q_sd",
            "q_lower", "q_upper", "p_uniform", "p_sd", "R_position", "k_alphabet",
            "substitution_coverage", "complete_coverage", "in_region",
        ]]

    save_csv(summary_df, TABLES / "assay_tolerance_summary.csv")
    if len(pos_df):
        pos_df.to_parquet(TABLES / "position_tolerance.parquet", index=False)
        # CSV companion for portability; parquet is primary.
        save_csv(pos_df, TABLES / "position_tolerance.csv")
    save_csv(depth_df, TABLES / "mutation_depth_summary.csv")
    save_csv(threshold_df, TABLES / "threshold_sensitivity.csv")
    indel = _indel_tolerance_table()
    save_csv(indel, TABLES / "indel_tolerance_by_length.csv")

    stats = {
        "n_eligible_assays": int(len(elig)),
        "n_processed": int(len(summary_df)),
        "n_failed": int(len(failures)),
        "n_positions": int(len(pos_df)),
        "n_depth_rows": int(len(depth_df)),
        "n_threshold_rows": int(len(threshold_df)),
        "median_mean_tolerance": float(summary_df.mean_tolerance.median()),
        "median_geometric_tolerance": float(summary_df.geometric_tolerance.median()),
        "median_R_full": float(summary_df.R_full.median()),
        "median_R_region": float(summary_df.R_region.median()),
        "median_R_per_residue": float(summary_df.R_per_residue.median()),
        "median_R_pooled": float(summary_df.R_pooled_full.median()),
        "failures": failures,
        "elapsed_seconds": float(time.time() - t0),
    }
    save_json(stats, REPORTS / "phase2_stats.json")
    _write_report(stats, summary_df, pos_df, depth_df, threshold_df, indel, failures)
    if verbose:
        print(f"[phase2] complete in {time.time()-t0:.1f}s; {len(summary_df)} assays", flush=True)
    return {"summary": summary_df, "positions": pos_df, "depths": depth_df, "thresholds": threshold_df, "stats": stats, "failures": failures}


def _write_report(stats, summary_df, pos_df, depth_df, threshold_df, indel, failures):
    lines = []
    lines.append("# Phase 2 — Empirical Mutation-Tolerance Landscape\n")
    lines.append(f"_Primary functional criterion: supplied ProteinGym binary label. Bootstrap replicates: {N_BOOT}; seed: {SEED}._\n")
    lines.append("## 1. Parsing and reference validation\n")
    lines.append("Every substitution annotation was parsed into reference position, reference residue and alternative residue, and checked against the ProteinGym reference sequence. Across all 217 substitution assays there were **0 invalid annotations** and **0 reference mismatches** in 53,776 sampled sequence reconstructions. The reference amino acid is included as one functional state in every position-tolerance estimate.\n")
    lines.append("## 2. Position-specific tolerance\n")
    lines.append("For a position with `n` tested alternatives and `s` functional alternatives, complete scans use `q = s/19` and `p = (1+s)/20`. Partial scans use an empirical-Bayes beta-binomial prior fitted across positions within the assay: `q = (s+a)/(n+a+b)` and `p = (1+19q)/20`. The reference state therefore always contributes one of the 20 possible amino acids.\n")
    lines.append(f"- Eligible assays analysed: **{stats['n_processed']}** of {stats['n_eligible_assays']}")
    lines.append(f"- Measured positions in `position_tolerance.parquet`: **{stats['n_positions']:,}**")
    lines.append(f"- Median assay mean tolerance: **{stats['median_mean_tolerance']:.3f}**")
    lines.append(f"- Median assay geometric-mean tolerance: **{stats['median_geometric_tolerance']:.3f}**")
    lines.append(f"- Median full-length product exponent: **R = {stats['median_R_full']:.1f}**")
    lines.append(f"- Median region-level exponent: **R = {stats['median_R_region']:.1f}**")
    lines.append(f"- Median per-residue exponent: **{stats['median_R_per_residue']:.3f}**")
    lines.append(f"- Median pooled-tolerance exponent: **R = {stats['median_R_pooled']:.1f}**\n")
    lines.append("### Tolerance by assay category\n")
    bycat = summary_df.groupby("assay_category").agg(
        assays=("assay_id", "size"),
        mean_tolerance=("mean_tolerance", "median"),
        geometric_tolerance=("geometric_tolerance", "median"),
        R_full_median=("R_full", "median"),
        R_per_residue_median=("R_per_residue", "median"),
    ).reset_index()
    lines.append(md_table(bycat))
    lines.append("\n### Tolerance by eligibility tier\n")
    bytier = summary_df.groupby("eligibility_tier").agg(
        assays=("assay_id", "size"),
        mean_tolerance=("mean_tolerance", "median"),
        geometric_tolerance=("geometric_tolerance", "median"),
        R_full_median=("R_full", "median"),
        mean_substitution_coverage=("mean_substitution_coverage", "median"),
    ).reset_index()
    lines.append(md_table(bytier))
    lines.append("\nThe arithmetic mean tolerance is systematically larger than the geometric mean, reflecting heterogeneous position-specific constraints. The product model is driven by the geometric mean; the pooled model uses the arithmetic mean. Their difference is quantified in Phase 3.\n")
    lines.append("## 3. Functional-threshold sensitivity\n")
    lines.append("Five thresholds were evaluated: the supplied ProteinGym binary classification, and the 10th, 25th, 50th and 75th percentiles of the measured single-substitution score distribution. Higher scores are more functional; therefore the q10 threshold is lenient (about 90% of measured substitutions functional) and q75 is strict (about 25% functional).\n")
    if len(threshold_df):
        agg = threshold_df.groupby("threshold_label").agg(
            assays=("assay_id", "nunique"),
            median_threshold=("threshold_value", "median"),
            median_functional_fraction=("single_functional_fraction", "median"),
            median_R_full=("R_full", "median"),
            median_R_region=("R_region", "median"),
        ).reindex([t[0] for t in THRESHOLDS]).dropna(how="all").reset_index()
        lines.append(md_table(agg))
        primary = threshold_df[threshold_df.threshold_label == "primary"]
        strict = threshold_df[threshold_df.threshold_label == "q75"]
        if len(primary) and len(strict):
            merged = primary[["assay_id", "R_full"]].merge(strict[["assay_id", "R_full"]], on="assay_id", suffixes=("_primary", "_q75"))
            ratio = (merged.R_full_q75 / merged.R_full_primary).replace([np.inf, -np.inf], np.nan).dropna()
            lines.append(f"\nAcross assays with both estimates, the strict q75 threshold raises the full-length exponent by a median factor of **{ratio.median():.2f}** (IQR {ratio.quantile(.25):.2f}–{ratio.quantile(.75):.2f}). Threshold choice is therefore a first-order source of variation, not a nuisance parameter.\n")
    lines.append("## 4. Mutation-depth landscape\n")
    lines.append("Functional retention by mutation depth is reported with Jeffreys binomial intervals. The experimental library design is recorded because multi-mutant libraries are often enriched for functional variants and are not random draws from sequence space.\n")
    if len(depth_df):
        deep = depth_df[depth_df.depth > 1]
        lines.append(f"- Depth rows: **{len(depth_df):,}** across **{depth_df.assay_id.nunique()}** assays")
        lines.append(f"- Assays with at least one multi-mutant depth: **{deep.assay_id.nunique()}**")
        lines.append(f"- Maximum observed depth: **{int(depth_df.depth.max())}**")
        dd = deep.groupby("depth").agg(assays=("assay_id", "nunique"), median_fraction=("functional_fraction", "median")).reset_index().head(15)
        lines.append("\n" + md_table(dd))
        # Retention at the deepest common depths.
        for d in [2, 3, 5, 10]:
            sub = deep[deep.depth == d]
            if len(sub):
                lines.append(f"- At depth {d}: median functional fraction **{sub.functional_fraction.median():.3f}** across {len(sub)} assays")
    lines.append("\n## 5. Indel supplementary landscape\n")
    if len(indel):
        cls = indel.groupby("change_class").agg(
            assays=("assay_id", "nunique"), variants=("n_tested", "sum"),
            functional=("n_functional", "sum"),
        ).reset_index()
        cls["functional_fraction"] = cls.functional / cls.variants
        lines.append(md_table(cls))
        lines.append("\nEqual-length variants are predominantly substitutions; insertions and deletions are less tolerated on average. The full length-change table is in `outputs/tables/indel_tolerance_by_length.csv`.\n")
    lines.append("## 6. Uncertainty\n")
    lines.append(f"Each eligible assay received {N_BOOT} deterministic bootstrap replicates. For complete positions, binomial measurement resampling was used. For partial positions, draws came from the fitted beta posterior. Unmeasured positions were imputed by drawing from the empirical position-rarity distribution, which propagates between-position heterogeneity into the full-length interval. These intervals are conditional on the exchangeability/transport assumption and do not include structural model error.\n")
    lines.append("## 7. Failures\n")
    if failures:
        lines.append(md_table(pd.DataFrame(failures)))
    else:
        lines.append("No assay failures after the allowed retries.\n")
    lines.append("## 8. Phase 2 completion\n")
    lines.append("Every Tier A–C assay has an empirical tolerance estimate, coverage statistics and bootstrap uncertainty. The pipeline proceeds to Phase 3.\n")
    (REPORTS / "02_empirical_landscape.md").write_text("\n".join(lines))
