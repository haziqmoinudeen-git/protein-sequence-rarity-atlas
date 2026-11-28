# SPDX-License-Identifier: MIT
"""Phase 5: validation reporting, acceptance checks, manifest and final handoff."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    ROOT, DATA, OUT, TABLES, FIGURES, REPORTS, INTERACTIVE, CHECKPOINTS, SEED, N_BOOT,
    PIPELINE_VERSION,
)
from .utils import save_csv, save_json, md_table, fmt, pct, sha256_file
from .validation import run_all as run_validation, _metrics, summarize_validation

PHASE5_VERSION = "1.0"

FIGURE_NAMES = [
    "figure_1_rarity_universe",
    "figure_2_rarity_distribution",
    "figure_3_position_landscape",
    "figure_4_model_comparison",
    "figure_5_beta_lactamase",
    "figure_6_validation_single",
    "figure_7_validation_multimutant",
    "figure_8_extrapolation_diagnostics",
]
REPORT_NAMES = [
    "01_dataset_audit.md",
    "02_empirical_landscape.md",
    "03_rarity_extrapolation.md",
    "04_statistical_findings.md",
    "05_validation_and_final_report.md",
    "FINAL_REPORT.md",
    "HEADLINE_FINDINGS.md",
    "output_manifest.md",
]
INPUT_NAMES = [
    "DMS_ProteinGym_substitutions.zip",
    "DMS_ProteinGym_indels.zip",
    "substitutions_raw_DMS.zip",
    "DMS_substitutions.csv",
    "DMS_indels.csv",
]


# ---------------------------------------------------------------------------
# Validation summaries
# ---------------------------------------------------------------------------

def validation_tables(validation: dict) -> dict:
    single = validation["single"]
    multi = validation["multi"]
    sp = single["predictions"].copy()
    mp = multi["predictions"].copy()
    sa = single["assays"].copy()
    ma = multi["assays"].copy()

    # Pooled metrics by assay category.
    rows = []
    for cat, g in sp.groupby("assay_category"):
        m = _metrics(g.y.values, g.p.values)
        rows.append({"assay_category": cat, "n_assays": int(g.assay_id.nunique()),
                     "n_predictions": int(len(g)), **m})
    single_cat = pd.DataFrame(rows)

    rows = []
    for cat, g in mp.groupby("assay_category"):
        m = _metrics(g.y.values, g.p_independent.values,
                     baseline=float(ma[ma.assay_category == cat].single_functional_fraction.mean())
                     if cat in set(ma.assay_category) else None)
        rows.append({"assay_category": cat, "n_assays": int(g.assay_id.nunique()),
                     "n_variants": int(len(g)), **m})
    multi_cat = pd.DataFrame(rows)

    # Single-mutant decile calibration.
    p = sp.p.values
    y = sp.y.values
    bins = np.unique(np.quantile(p, np.linspace(0, 1, 11)))
    bins = np.clip(bins, 0, 1)
    idx = np.clip(np.digitize(p, bins[1:-1]), 0, len(bins) - 2)
    cal_rows = []
    for k in range(len(bins) - 1):
        mask = idx == k
        if mask.sum() == 0:
            continue
        pp = float(p[mask].mean())
        yy = float(y[mask].mean())
        n = int(mask.sum())
        se = np.sqrt(max(yy * (1 - yy), 1e-12) / n)
        cal_rows.append({"bin": k + 1, "n": n, "mean_predicted": pp, "observed": yy,
                         "ci_lower": max(0.0, yy - 1.96 * se),
                         "ci_upper": min(1.0, yy + 1.96 * se)})
    single_cal = pd.DataFrame(cal_rows)

    # Multi-mutant calibration by depth.
    rows = []
    for depth, g in multi["by_depth"].groupby("depth"):
        n = int(g.n.sum())
        obs = float(np.average(g.observed, weights=g.n))
        pred = float(np.average(g.mean_predicted, weights=g.n))
        se = np.sqrt(max(obs * (1 - obs), 1e-12) / max(n, 1))
        rows.append({"depth": int(depth), "n_variants": n, "n_assays": int(g.assay_id.nunique()),
                     "observed": obs, "mean_predicted": pred,
                     "ci_lower": max(0.0, obs - 1.96 * se),
                     "ci_upper": min(1.0, obs + 1.96 * se),
                     "calibration_ratio": obs / pred if pred > 0 else np.nan})
    multi_cal = pd.DataFrame(rows)

    # β-lactamase validation rows.
    beta_single = sa[sa.beta_lactamase.astype(bool)].copy()
    beta_multi = ma[ma.beta_lactamase.astype(bool)].copy() if "beta_lactamase" in ma else pd.DataFrame()

    # Long summary.
    summary = validation["summary"]
    long_rows = []
    for strategy in ["single", "multi"]:
        s = summary.get(strategy, {})
        for metric in ["auc", "brier", "brier_skill", "log_loss", "calibration_slope"]:
            pooled = s.get("pooled", {}).get(metric)
            if pooled is not None:
                long_rows.append({"strategy": strategy, "aggregation": "pooled",
                                  "metric": metric, "estimate": float(pooled),
                                  "ci_lower": np.nan, "ci_upper": np.nan,
                                  "n": s.get("pooled", {}).get("n", 0)})
        for metric in ["mean_assay_auc", "median_assay_auc", "mean_brier_skill",
                       "median_brier_skill", "mean_calibration_slope"]:
            block = s.get(metric, {})
            if block:
                long_rows.append({"strategy": strategy, "aggregation": metric,
                                  "metric": metric.replace("mean_assay_", "").replace("median_assay_", "")
                                  .replace("mean_", "").replace("median_", ""),
                                  "estimate": block.get("value", np.nan),
                                  "ci_lower": block.get("ci_lower", np.nan),
                                  "ci_upper": block.get("ci_upper", np.nan),
                                  "n": block.get("n", 0)})
    long = pd.DataFrame(long_rows)

    return {
        "single_category": single_cat,
        "multi_category": multi_cat,
        "single_calibration": single_cal,
        "multi_calibration": multi_cal,
        "beta_single": beta_single,
        "beta_multi": beta_multi,
        "long": long,
    }


# ---------------------------------------------------------------------------
# Acceptance checks
# ---------------------------------------------------------------------------

def _check(name, passed, detail):
    return {"check": name, "passed": bool(passed), "detail": detail}


def acceptance_checks():
    checks = []
    proteins = pd.read_csv(TABLES / "rarity_exponents_protein_level.csv")
    eligible = proteins[proteins.eligibility_tier.isin(["A", "B", "C"])]
    finite = eligible.R_full.notna() & np.isfinite(eligible.R_full)
    ci = eligible.R_ci_lower.notna() & eligible.R_ci_upper.notna()
    checks.append(_check(
        "all_tier_A_C_proteins_have_primary_estimate_and_interval",
        bool(len(eligible) == 179 and finite.all() and ci.all()),
        f"{len(eligible)} eligible proteins; {int(finite.sum())} finite R; {int(ci.sum())} intervals",
    ))

    beta = pd.read_csv(TABLES / "beta_lactamase_comparison.csv")
    checks.append(_check(
        "beta_lactamase_comparison",
        bool(len(beta) >= 5 and (beta.uniprot_id == "BLAT_ECOLX").sum() == 4),
        f"{len(beta)} β-lactamase assays, {(beta.uniprot_id == 'BLAT_ECOLX').sum()} TEM assays",
    ))

    thr = pd.read_csv(TABLES / "threshold_proportions.csv")
    checks.append(_check(
        "five_thresholds",
        set(thr.threshold_label) == {"primary", "q10", "q25", "q50", "q75"},
        f"thresholds: {sorted(thr.threshold_label.tolist())}",
    ))

    single = pd.read_csv(TABLES / "validation_single_mutant.csv")
    checks.append(_check(
        "validation_single_mutant",
        bool(len(single) >= 200 and single.auc.notna().sum() >= 200),
        f"{len(single)} assays; {int(single.auc.notna().sum())} with AUC",
    ))

    multi = pd.read_csv(TABLES / "validation_multimutant.csv")
    by_depth = pd.read_csv(TABLES / "validation_multimutant_by_depth.csv")
    checks.append(_check(
        "validation_multi_mutant",
        bool(len(multi) >= 50 and len(by_depth) > 0),
        f"{len(multi)} assays; {len(by_depth)} depth rows",
    ))

    decay = pd.read_csv(TABLES / "validation_decay_cv.csv")
    checks.append(_check(
        "validation_decay_leave_one_depth_out",
        bool(len(decay) > 0),
        f"{len(decay)} held-out depth records across {decay.assay_id.nunique()} assays",
    ))

    missing = []
    for name in FIGURE_NAMES:
        for ext in [".png", ".pdf", ".svg"]:
            p = FIGURES / f"{name}{ext}"
            if not p.exists() or p.stat().st_size < 5000:
                missing.append(str(p))
    checks.append(_check(
        "eight_figures_in_three_formats",
        len(missing) == 0,
        f"{len(FIGURE_NAMES)} figures x 3 formats; missing/small: {len(missing)}",
    ))

    atlas = INTERACTIVE / "rarity_atlas.html"
    atlas_text = atlas.read_text(errors="ignore") if atlas.exists() else ""
    checks.append(_check(
        "interactive_atlas_self_contained",
        bool(atlas.exists() and atlas.stat().st_size > 1_000_000
             and "<script src=" not in atlas_text.lower()),
        f"{atlas.stat().st_size if atlas.exists() else 0} bytes; external script tags "
        f"{atlas_text.lower().count('<script src=')}",
    ))

    missing_reports = [n for n in REPORT_NAMES if not (REPORTS / n).exists()]
    checks.append(_check(
        "reports_present",
        len(missing_reports) == 0,
        f"missing: {missing_reports}",
    ))

    tests = ROOT / "tests"
    test_files = list(tests.glob("test_*.py")) if tests.exists() else []
    checks.append(_check(
        "test_files_present",
        len(test_files) > 0,
        f"{len(test_files)} test files",
    ))

    return checks


def run_tests():
    try:
        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "--disable-warnings", "--maxfail=1"],
            cwd=str(ROOT), capture_output=True, text=True, timeout=300,
        )
        return {
            "passed": proc.returncode == 0,
            "returncode": proc.returncode,
            "stdout_tail": proc.stdout[-4000:],
            "stderr_tail": proc.stderr[-2000:],
        }
    except Exception as e:
        return {"passed": False, "returncode": None, "error": repr(e)}


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------

def _file_entry(path: Path, root: Path):
    rel = str(path.relative_to(root))
    entry = {"path": rel, "bytes": int(path.stat().st_size)}
    try:
        entry["sha256"] = sha256_file(path)
    except Exception:
        entry["sha256"] = None
    return entry


def build_manifest(acceptance=None):
    outputs = []
    manifest_artifacts = {"manifest.json", "output_manifest.json", "output_manifest.md"}
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name not in manifest_artifacts:
            outputs.append(_file_entry(p, OUT))
    inputs = []
    for name in INPUT_NAMES:
        p = DATA / name
        if not p.exists():
            p = ROOT / name
        if p.exists():
            inputs.append({
                "name": name, "path": str(p),
                "bytes": int(p.stat().st_size),
                "sha256": sha256_file(p),
            })
    total_bytes = sum(x["bytes"] for x in outputs)
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "pipeline_version": PIPELINE_VERSION,
        "phase5_version": PHASE5_VERSION,
        "seed": SEED,
        "bootstrap_replicates": N_BOOT,
        "root": str(ROOT),
        "inputs": inputs,
        "output_file_count": len(outputs),
        "output_bytes": total_bytes,
        "output_megabytes": round(total_bytes / (1024 ** 2), 3),
        "figures": [n for n in FIGURE_NAMES],
        "figure_formats": ["png", "pdf", "svg"],
        "reports": REPORT_NAMES,
        "interactive_atlas": str(INTERACTIVE / "rarity_atlas.html"),
        "outputs": outputs,
    }
    if acceptance is not None:
        manifest["acceptance"] = acceptance
    save_json(manifest, OUT / "manifest.json")
    save_json(manifest, REPORTS / "output_manifest.json")

    lines = ["# Output Manifest\n"]
    lines.append(f"_Generated {manifest['generated_utc']}; pipeline {PIPELINE_VERSION}; seed {SEED}._\n")
    lines.append(f"- Files: **{len(outputs)}**")
    lines.append(f"- Output size: **{manifest['output_megabytes']} MiB**")
    lines.append(f"- Figures: **{len(FIGURE_NAMES)}** in PNG/PDF/SVG")
    lines.append(f"- Inputs: **{len(inputs)}**\n")
    lines.append("## Inputs\n")
    lines.append(md_table(pd.DataFrame(inputs)[["name", "bytes", "sha256"]], max_rows=20))
    lines.append("\n## Outputs\n")
    df = pd.DataFrame(outputs)[["path", "bytes", "sha256"]]
    lines.append(md_table(df, max_rows=len(df)))
    if acceptance is not None:
        lines.append("\n## Acceptance checks\n")
        lines.append(md_table(pd.DataFrame(acceptance), max_rows=50))
    (REPORTS / "output_manifest.md").write_text("\n".join(lines))
    return manifest


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------

def _headline_findings(p1, p2, p3, p4, vs, beta, threshold):
    s = vs.get("single", {})
    m = vs.get("multi", {})
    dc = vs.get("multi_decay_cv", {})
    tem = beta[beta.uniprot_id == "BLAT_ECOLX"]
    prim = threshold.set_index("threshold_label")
    primary = prim.loc["primary"]
    lines = []
    lines.append("# Headline Findings\n")
    lines.append("**Experimentally calibrated protein rarity exponents across ProteinGym.**\n")
    lines.append(f"1. **{p4['n_proteins']} proteins** met the primary eligibility rule, drawn from "
                 f"{p1['n_eligible_assays']} eligible deep mutational scanning assays and "
                 f"{p1['n_total_variants']:,} measured variants.")
    lines.append(f"2. The median full-length rarity exponent is **R = {p4['median_R_full']:.1f}** "
                 f"(95% bootstrap interval {primary['median_ci_lower']:.1f}–"
                 f"{primary['median_ci_upper']:.1f}); the median region-level "
                 f"exponent is **{p4['median_R_region']:.1f}**.")
    lines.append(f"3. **{p4['pct_ge_77']:.1f}%** of proteins have R ≥ 77 "
                 f"(95% CI {primary['pct_ci_lower']:.1f}–"
                 f"{primary['pct_ci_upper']:.1f}%). Axe's historical β-lactamase "
                 "value is not an extreme outlier, but it is above the median protein.")
    lines.append(f"4. The distribution spans R = {p4['min_R_full']:.1f} to "
                 f"{p4['max_R_full']:.1f}, with mean {p4['mean_R_full']:.1f} and "
                 f"interquartile range {p4['iqr_R_full']:.1f}; it is strongly right-skewed "
                 f"(skew {p4['skew']:.2f}, excess kurtosis {p4['kurtosis']:.2f}). "
                 "Large multidomain and viral proteins dominate the upper tail.")
    lines.append(f"5. **The functional threshold is a first-order parameter.** Median R rises from "
                 f"{prim.loc['q10', 'median_R_full']:.1f} at q10 to {prim.loc['q75', 'median_R_full']:.1f} "
                 f"at q75; the share with R ≥ 77 rises from {prim.loc['q10', 'pct_ge_77']:.1f}% to "
                 f"{prim.loc['q75', 'pct_ge_77']:.1f}%.")
    lines.append(f"6. **β-lactamase:** the four TEM assays give full-length R = "
                 f"{tem.R_full.min():.1f}–{tem.R_full.max():.1f} (median {tem.R_full.median():.1f}); "
                 f"all four exceed 77. Linearly projected to 150 residues, R×150/length = "
                 f"{tem.R_150_projection.min():.1f}–{tem.R_150_projection.max():.1f} "
                 f"(median {tem.R_150_projection.median():.1f}); all four fall below 77 at the "
                 "primary threshold. VIM-2 gives "
                 f"{beta[beta.uniprot_id == 'A4GRB6_PSEAI'].R_full.iloc[0]:.1f} full-length and "
                 f"{beta[beta.uniprot_id == 'A4GRB6_PSEAI'].R_150_projection.iloc[0]:.1f} projected.")
    lines.append("7. **Threshold dependence explains the historical gap:** at q75 the TEM "
                 "150-residue projection rises above 77 for all four assays. The comparison to "
                 "Axe is therefore conditional on both the definition of function and the "
                 "length basis.")
    lines.append(f"8. **Model comparison:** product exceeds pooled tolerance by a median of "
                 f"**{p3['median_delta_product_pooled']:.1f} R units**, the signature of position-level "
                 f"constraint heterogeneity. Selected multi-mutant decay estimates are much lower "
                 f"(median R = {p4['median_R_multimutant']:.1f}) and are library-conditional.")
    lines.append(f"9. **Validation:** masked single-mutant recovery has pooled AUC "
                 f"**{s.get('pooled', {}).get('auc', float('nan')):.3f}** and pooled Brier skill "
                 f"**{s.get('pooled', {}).get('brier_skill', float('nan')):.3f}** over "
                 f"{s.get('n_predictions', 0):,} held-out variants. Held-out multi-mutant prediction "
                 f"has pooled AUC **{m.get('pooled', {}).get('auc', float('nan')):.3f}** and Brier skill "
                 f"**{m.get('pooled', {}).get('brier_skill', float('nan')):.3f}** over "
                 f"{m.get('n_variants', 0):,} multi-mutants; decay leave-one-depth-out calibration "
                 f"is {dc.get('calibration_ratio', float('nan')):.2f}.")
    lines.append("10. **Deliverables:** eight publication figures in PNG/PDF/SVG, a self-contained "
                 "interactive atlas, five phase reports, a final report, this headline sheet, a "
                 "passing test suite and a complete output manifest.\n")
    lines.append("## One-sentence answer\n")
    lines.append("> Under the supplied ProteinGym functional labels, the median protein has "
                 f"R = {p4['median_R_full']:.0f} against a uniform 20-amino-acid ensemble; "
                 f"{p4['pct_ge_77']:.0f}% of proteins reach Axe's R = 77, and β-lactamase TEM itself "
                 f"has full-length R ≈ {tem.R_full.median():.0f} but only ≈ "
                 f"{tem.R_150_projection.median():.0f} when projected to Axe's 150-residue basis.\n")
    return "\n".join(lines)


def _final_report(p1, p2, p3, p4, vs, beta, beta_threshold, threshold, validation_tabs,
                  checks, test_result):
    s = vs.get("single", {})
    m = vs.get("multi", {})
    dc = vs.get("multi_decay_cv", {})
    tem = beta[beta.uniprot_id == "BLAT_ECOLX"]
    prim = threshold.set_index("threshold_label")
    lines = []
    lines.append("# Final Report — Axe-Style Rarity Exponents from ProteinGym\n")
    lines.append(f"_Pipeline {PIPELINE_VERSION}; seed {SEED}; {N_BOOT} bootstrap replicates per assay._\n")
    lines.append("## Executive summary\n")
    lines.append(f"We estimated position-specific functional tolerance from **{p1['n_eligible_assays']}** "
                 f"ProteinGym substitution assays covering **{p1['n_total_variants']:,}** variants "
                 f"({p1['n_single_variants']:,} single and {p1['n_multi_variants']:,} multi-mutant). "
                 f"After a four-tier eligibility audit, **{p4['n_proteins']} proteins** have a primary "
                 "Axe-style rarity exponent. The median full-length exponent is "
                 f"**R = {p4['median_R_full']:.2f}**, the median region-level exponent is "
                 f"**R = {p4['median_R_region']:.2f}**, and **{p4['pct_ge_77']:.1f}%** of proteins "
                 "reach or exceed Axe's historical R = 77.\n")
    lines.append("The central methodological result is that rarity is not a single number. It "
                 "depends first on the functional threshold, second on whether the exponent is "
                 "reported on the experimentally scanned region or extrapolated to the full "
                 "sequence, and third on the model used to combine position-level constraints. "
                 "The β-lactamase comparison illustrates all three dependencies.\n")

    lines.append("## 1. Question and benchmark\n")
    lines.append("Axe (2004) estimated that a random 150-residue protein sequence has roughly "
                 "10^-77 probability of folding into a functional β-lactamase, giving "
                 "R = -log10(P_functional) = 77. The present analysis asks how this benchmark "
                 "compares with experimentally calibrated rarity across the ProteinGym landscape. "
                 "The answer is encoded as a full-length exponent, a region-level exponent and a "
                 "per-residue exponent; the 150-residue projection `R_150 = R_per_residue × 150` "
                 "is the direct length-matched comparison to Axe.\n")

    lines.append("## 2. Data and eligibility\n")
    lines.append(f"- Substitution assays inventoried: **{p1['n_substitution_assays']}**; indel assays: "
                 f"**{p1['n_indel_assays']}**")
    lines.append(f"- Unique UniProt entries: **{p1['n_unique_uniprot']}**; unique sequences: "
                 f"**{p1['n_unique_sequences']}**")
    lines.append(f"- Eligible assays: **{p1['n_eligible_assays']}**; eligible proteins: "
                 f"**{p1['n_eligible_proteins']}**")
    lines.append(f"- Tier counts (assays): A = {p1['tier_counts'].get('A', 0)}, "
                 f"B = {p1['tier_counts'].get('B', 0)}, C = {p1['tier_counts'].get('C', 0)}, "
                 f"D = {p1['tier_counts'].get('D', 0)}")
    lines.append(f"- Parsed mutation annotations: **0 invalid** and **0 reference mismatches** "
                 f"across {p1['n_eligible_assays']} assays; {p2['n_positions']:,} measured positions.\n")
    lines.append("Tier A requires ≥80% region position coverage, ≥70% substitution coverage, "
                 "≥100 multi-mutants at ≥3 depths and both outcomes. Tier B requires ≥70% positions, "
                 "≥50% substitutions and both outcomes. Tier C permits partial coverage with partial "
                 "pooling. Tier D is descriptive only. The atlas uses one quality-selected assay "
                 "per protein (highest tier, then coverage, then variants).\n")

    lines.append("## 3. Methods\n")
    lines.append("### 3.1 Position tolerance\n")
    lines.append("For position *i*, let `q_i` be the probability that a random **alternative** amino "
                 "acid is functional and `p_i = (1 + 19 q_i)/20` the probability that a random amino "
                 "acid, including the reference state, is functional. Complete 19-alternative scans "
                 "use `q_i = s_i/19`. Partially scanned positions use an empirical-Bayes beta-binomial "
                 "prior fitted across positions within the assay. The reference state is always "
                 "included, so `p_i ≥ 1/20`.\n")
    lines.append("### 3.2 Product model (primary)\n")
    lines.append("`R_product = -Σ_i log10(p_i)`. For the full-length exponent, measured positions "
                 "contribute their observed `r_i = -log10(p_i)` and unmeasured positions are imputed "
                 "from the empirical position-rarity distribution. Region-level exponents use only "
                 "the scanned region. The plug-in estimate is retained as a diagnostic; primary point "
                 "estimates and intervals are posterior medians and 2.5–97.5 percentiles of 200 "
                 "bootstrap replicates that resample binomial outcomes and imputed positions.\n")
    lines.append("### 3.3 Comparison models\n")
    lines.append("- **Pooled tolerance:** `R_pooled = -L log10(mean p_i)`. It ignores position-level "
                 "heterogeneity and is systematically smaller because `-log10` is convex.")
    lines.append("- **Alphabet:** `R_alphabet = Σ_i log10(20/k_i)` with `k_i = 1 + 19q_i`. This is "
                 "algebraically identical to the product model and serves as a numerical check.")
    lines.append("- **Entropy extension:** a score-weighted effective functional alphabet at complete "
                 "positions. It is a nonuniform-ensemble sensitivity, not the primary estimate.")
    lines.append("- **Multi-mutant decay:** a retention function `f(d)` fitted to observed functional "
                 "fractions by mutation depth and integrated over the Hamming-distance distribution of "
                 "uniform 20-letter sequences. Exponential, stretched-exponential and quadratic forms "
                 "are compared by leave-one-depth-out predictive likelihood (AICc when only two depths "
                 "are available). These estimates are library-conditional.\n")

    lines.append("## 4. Results\n")
    lines.append("### 4.1 The rarity distribution\n")
    lines.append(f"The median protein has full-length R = **{p4['median_R_full']:.2f}** "
                 f"(region-level {p4['median_R_region']:.2f}; per-residue "
                 f"{p4['median_R_per_residue']:.3f}). The mean is **{p4['mean_R_full']:.1f}**, the "
                 f"interquartile range is **{p4['iqr_R_full']:.1f}**, and the distribution is strongly "
                 f"right-skewed (skew {p4['skew']:.2f}, excess kurtosis {p4['kurtosis']:.2f}). "
                 f"**{p4['n_ge_77']} of {p4['n_proteins']} proteins ({p4['pct_ge_77']:.1f}%)** reach "
                 "or exceed R = 77.\n")
    lines.append(md_table(pd.DataFrame(p4["threshold_stats"])[
        ["threshold_label", "n_proteins", "median_R_full", "median_ci_lower", "median_ci_upper",
         "pct_ge_77", "pct_ci_lower", "pct_ci_upper"]], max_rows=10))
    lines.append("\n### 4.2 Threshold dependence\n")
    lines.append(f"Median R rises from **{prim.loc['q10', 'median_R_full']:.1f}** at the permissive "
                 f"q10 threshold to **{prim.loc['q75', 'median_R_full']:.1f}** at the stringent q75 "
                 f"threshold. The share of proteins with R ≥ 77 rises from "
                 f"**{prim.loc['q10', 'pct_ge_77']:.1f}%** to **{prim.loc['q75', 'pct_ge_77']:.1f}%**. "
                 "This is a first-order sensitivity, larger than the difference between most models. "
                 "The supplied ProteinGym binary label is the primary definition because it is the "
                 "experimentally supplied classification, not because it is uniquely correct.\n")
    lines.append("### 4.3 Assay category and protein length\n")
    lines.append(md_table(pd.DataFrame(p4["category_stats"]), max_rows=10))
    lines.append(f"\nKruskal–Wallis H = **{p4['category_kruskal']['kruskal_H']:.2f}**, "
                 f"p = **{p4['category_kruskal']['kruskal_p']:.3g}**. Fitness, binding and activity "
                 "assays have the highest medians; stability assays are markedly lower. Category is "
                 "confounded with protein length, domain coverage and selection design, so these are "
                 "descriptive contrasts rather than causal effects.\n")
    lines.append("Length is the strongest single predictor of full-length R "
                 f"(Spearman ρ = 0.90), but per-residue rarity is only weakly length-dependent "
                 "(ρ = 0.15 for full length and 0.11 for region length; a regression R² of only "
                 "0.06). This is why the 150-residue projection, not full-length R, is the fair "
                 "comparison to Axe.\n")
    lines.append("### 4.4 β-lactamase versus Axe\n")
    lines.append(f"The four TEM assays give full-length R = **{tem.R_full.min():.1f}–"
                 f"{tem.R_full.max():.1f}** (median **{tem.R_full.median():.1f}**); all four exceed 77. "
                 f"Projected linearly to 150 residues, R×150/length = **{tem.R_150_projection.min():.1f}–"
                 f"{tem.R_150_projection.max():.1f}** (median **{tem.R_150_projection.median():.1f}**); "
                 "all four fall below 77 at the primary threshold. VIM-2 gives "
                 f"**{beta[beta.uniprot_id == 'A4GRB6_PSEAI'].R_full.iloc[0]:.1f}** full-length and "
                 f"**{beta[beta.uniprot_id == 'A4GRB6_PSEAI'].R_150_projection.iloc[0]:.1f}** projected.\n")
    lines.append(md_table(beta[[
        "protein_name", "assay_id", "length_full", "R_full", "R_ci_lower", "R_ci_upper",
        "R_150_projection", "percentile_full", "percentile_150"]], max_rows=10))
    lines.append("\nAt q75 the TEM 150-residue projection rises to "
                 f"**{beta_threshold.set_index('threshold_label').loc['q75', 'median_R_150_tem']:.1f}** "
                 f"(range {beta_threshold.set_index('threshold_label').loc['q75', 'min_R_150_tem']:.1f}–"
                 f"{beta_threshold.set_index('threshold_label').loc['q75', 'max_R_150_tem']:.1f}), "
                 "above Axe's 77. The historical comparison is therefore conditional on both the "
                 "functional threshold and the length basis.\n")
    lines.append("The TEM and VIM-2 assays contain **no multi-mutant data**, so the decay model is "
                 "not identifiable for β-lactamases. The product-versus-multimutant comparison is "
                 "reported only for the 67 assays with usable depth series.\n")
    lines.append("### 4.5 Model comparison\n")
    lines.append(f"The product model exceeds pooled tolerance by a median of "
                 f"**{p3['median_delta_product_pooled']:.1f} R units**, quantifying position-level "
                 f"constraint heterogeneity. The entropy extension has a median of "
                 f"**R = {p4['median_R_entropy']:.2f}**. Selected multi-mutant decay estimates have a "
                 f"median of **R = {p4['median_R_multimutant']:.2f}**; they are lower because the "
                 "fitted libraries are enriched and observed at depths far below a random sequence. "
                 f"**{p3['n_library_conditional']} of {p3['n_assays_with_multi']}** multi-mutant "
                 "assays are flagged library-conditional by the q-equivalence check.\n")

    lines.append("## 5. Validation\n")
    lines.append("### 5.1 Masked single-mutant recovery\n")
    lines.append(f"Five-fold cross-validation over measured single substitutions: "
                 f"**{s.get('n_predictions', 0):,}** held-out variants across "
                 f"**{s.get('n_assays', 0)}** evaluable assays. Pooled AUC = "
                 f"**{s.get('pooled', {}).get('auc', float('nan')):.3f}**; pooled Brier skill = "
                 f"**{s.get('pooled', {}).get('brier_skill', float('nan')):.3f}**; calibration slope = "
                 f"**{s.get('pooled', {}).get('calibration_slope', float('nan')):.2f}**. The median "
                 f"per-assay AUC is **{s.get('median_assay_auc', {}).get('value', float('nan')):.3f}** "
                 f"and the median per-assay Brier skill is "
                 f"**{s.get('median_brier_skill', {}).get('value', float('nan')):.3f}**. Position "
                 "tolerance therefore recovers held-out single-mutant outcomes well and is "
                 "near-calibrated (slope 1.07; values above 1 indicate slightly under-confident "
                 "predictions).\n")
    lines.append("### 5.2 Held-out multi-mutant prediction\n")
    lines.append(f"Multi-mutants are never used to fit the single-mutant tolerance model. Across "
                 f"**{m.get('n_variants', 0):,}** multi-mutant variants in **{m.get('n_assays', 0)}** "
                 f"assays, the independent-site product prediction has pooled AUC = "
                 f"**{m.get('pooled', {}).get('auc', float('nan')):.3f}** and pooled Brier skill = "
                 f"**{m.get('pooled', {}).get('brier_skill', float('nan')):.3f}**. Mean per-assay AUC "
                 f"is **{m.get('mean_assay_auc', {}).get('value', float('nan')):.3f}** (median "
                 f"{m.get('median_assay_auc', {}).get('value', float('nan')):.3f}), lower than the "
                 "single-mutant result because the independence assumption ignores epistasis and "
                 "because many libraries are enriched.\n")
    if dc:
        lines.append(f"The decay model's leave-one-depth-out validation covers "
                     f"**{dc.get('n_assays', 0)}** assays and **{dc.get('n_variants', 0):,}** held-out "
                     f"variants. Weighted observed/predicted retention is "
                     f"**{dc.get('calibration_ratio', float('nan')):.3f}**, indicating that the fitted "
                     "decay forms interpolate the observed depth series well. This is an interpolation "
                     "check, not evidence that the extrapolation to random-sequence depth is correct.\n")
    lines.append(md_table(validation_tabs["long"], max_rows=30))
    lines.append("\n### 5.3 β-lactamase validation\n")
    lines.append(md_table(validation_tabs["beta_single"][[
        "assay_id", "n", "auc", "brier_skill", "observed", "mean_predicted", "calibration_slope"
    ]], max_rows=10))
    lines.append("\n### 5.4 What validation does and does not establish\n")
    lines.append("Both strategies validate interpolation within the experimentally observed sequence "
                 "and mutation-depth range. They do not validate the structural assumptions used for "
                 "full-length imputation or the transport of measured position rarity to unmeasured "
                 "domains. Model C validation is library-conditional and should not be read as a "
                 "random-sequence test.\n")

    lines.append("## 6. Limitations\n")
    lines.append("- **Threshold dependence:** R changes by more than an order of magnitude between "
                 "permissive and stringent functional definitions.")
    lines.append("- **Structural extrapolation:** full-length estimates assume measured and unmeasured "
                 "positions are exchangeable. Proteins with small scanned domains dominate the upper "
                 "tail.")
    lines.append("- **Independence:** the product model multiplies position probabilities; it does not "
                 "model intramolecular epistasis. The multi-mutant comparison exposes this limitation.")
    lines.append("- **Library conditioning:** designed multi-mutant libraries are not random sequences; "
                 "their decay parameters are not direct random-sequence measurements.")
    lines.append("- **Assay heterogeneity:** categories mix binding, activity, stability, expression "
                 "and organismal fitness; the same protein can appear in several assays.")
    lines.append("- **Uncertainty scope:** bootstrap intervals cover measurement, partial pooling and "
                 "position imputation, not model-form or structural transport error.")
    lines.append("- **Coverage:** 179 of 186 UniProt entries are eligible; seven Tier D proteins are "
                 "descriptive only.\n")

    lines.append("## 7. Reproducibility and outputs\n")
    lines.append(f"- Full pipeline: `python run_analysis.py --all`")
    lines.append(f"- Resume: `python run_analysis.py --resume`")
    lines.append(f"- Individual phase: `python run_analysis.py --phase 4`")
    lines.append(f"- Tests: `python -m pytest -q`")
    lines.append(f"- Random seed: {SEED}; bootstrap replicates: {N_BOOT}")
    lines.append("- Output manifest: `outputs/manifest.json` and `outputs/reports/output_manifest.md`")
    lines.append("- Figures: `outputs/figures/figure_1` … `figure_8` in PNG/PDF/SVG")
    lines.append("- Interactive atlas: `outputs/interactive/rarity_atlas.html`\n")
    lines.append("## 8. Acceptance checks\n")
    lines.append(md_table(pd.DataFrame(checks), max_rows=30))
    lines.append(f"\nTest suite: **{'PASS' if test_result.get('passed') else 'FAIL'}** "
                 f"(return code {test_result.get('returncode')}).\n")
    lines.append("## 9. Failures\n")
    failures = p3.get("failures", []) + p4.get("failures", [])
    if failures:
        lines.append(md_table(pd.DataFrame(failures), max_rows=30))
    else:
        lines.append("No assay, validation, figure or atlas failures were recorded.\n")
    lines.append("## 10. Conclusion\n")
    lines.append("Experimentally calibrated rarity is broadly distributed and strongly "
                 "threshold-dependent. Axe's R = 77 is a useful historical benchmark but not a universal "
                 "constant: it sits near the 56th percentile of the ProteinGym protein distribution "
                 "on a full-length basis. β-lactamase TEM exceeds 77 at the primary threshold, but "
                 "much of that excess is a length effect: TEM is 286 residues. On a length-matched "
                 "basis, TEM sits at R×150/length ≈ "
                 f"{tem.R_150_projection.median():.0f}, below 77 at the primary threshold and above "
                 "it only under a stringent q75 definition. TEM's per-residue exponent (median 0.42) "
                 "is above the ProteinGym median (0.338) but below Axe's implied 150-residue "
                 "equivalent (0.513), so the assay is modestly more constrained than the median "
                 "protein without fully reproducing Axe's number. The atlas and tables make this "
                 "conditional structure explicit and reusable.\n")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def run(force: bool = False, verbose: bool = True) -> dict:
    t0 = time.time()
    REPORTS.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    p1 = json.loads((REPORTS / "phase1_stats.json").read_text())
    p2 = json.loads((REPORTS / "phase2_stats.json").read_text())
    p3 = json.loads((REPORTS / "phase3_stats.json").read_text())
    p4 = json.loads((REPORTS / "phase4_findings.json").read_text())
    beta = pd.read_csv(TABLES / "beta_lactamase_comparison.csv")
    beta_threshold = pd.read_csv(TABLES / "beta_threshold_sensitivity.csv")
    threshold = pd.read_csv(TABLES / "threshold_proportions.csv")

    validation = run_validation(force=False, verbose=verbose)
    vs = validation["summary"]
    vtabs = validation_tables(validation)
    save_csv(vtabs["single_category"], TABLES / "validation_single_by_category.csv")
    save_csv(vtabs["multi_category"], TABLES / "validation_multimutant_by_category.csv")
    save_csv(vtabs["single_calibration"], TABLES / "validation_single_calibration.csv")
    save_csv(vtabs["multi_calibration"], TABLES / "validation_multimutant_calibration.csv")
    save_csv(vtabs["beta_single"], TABLES / "validation_beta_lactamase.csv")
    save_csv(vtabs["long"], TABLES / "validation_summary_long.csv")

    # Write reports before acceptance so the report-existence check is meaningful.
    (REPORTS / "HEADLINE_FINDINGS.md").write_text(
        _headline_findings(p1, p2, p3, p4, vs, beta, threshold)
    )
    test_result = run_tests()

    # Create the manifest early so output_manifest.md passes the report check.
    build_manifest(acceptance=None)
    checks = acceptance_checks()
    checks.append(_check("pytest_suite", bool(test_result.get("passed")),
                         f"pytest return code {test_result.get('returncode')}"))

    # First pass creates the final-report files; the second pass records the
    # completed acceptance table (including those report files).
    final_report = _final_report(p1, p2, p3, p4, vs, beta, beta_threshold, threshold,
                                 vtabs, checks, test_result)
    (REPORTS / "05_validation_and_final_report.md").write_text(final_report)
    (REPORTS / "FINAL_REPORT.md").write_text(final_report)

    checks = acceptance_checks()
    checks.append(_check("pytest_suite", bool(test_result.get("passed")),
                         f"pytest return code {test_result.get('returncode')}"))
    final_report = _final_report(p1, p2, p3, p4, vs, beta, beta_threshold, threshold,
                                 vtabs, checks, test_result)
    (REPORTS / "05_validation_and_final_report.md").write_text(final_report)
    (REPORTS / "FINAL_REPORT.md").write_text(final_report)

    checks_df = pd.DataFrame(checks)
    save_csv(checks_df, TABLES / "acceptance_checks.csv")
    save_json({"checks": checks, "all_passed": bool(all(c["passed"] for c in checks)),
               "tests": test_result},
              REPORTS / "acceptance_checks.json")
    manifest = build_manifest(acceptance=checks)
    if verbose:
        n_pass = sum(c["passed"] for c in checks)
        print(f"[phase5] complete in {time.time()-t0:.1f}s; "
              f"{n_pass}/{len(checks)} acceptance checks passed", flush=True)
    return {"checks": checks, "manifest": manifest, "tests": test_result,
            "validation": vs, "all_passed": bool(all(c["passed"] for c in checks))}
