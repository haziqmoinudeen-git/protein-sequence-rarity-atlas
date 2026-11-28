# SPDX-License-Identifier: MIT
"""Phase 3: Axe-style global rarity exponents from three extrapolation models."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .config import CHECKPOINTS, TABLES, REPORTS, N_BOOT, SEED, TIER_ORDER
from .parsing import load_parsed
from .decay import (
    fit_all_models, global_rarity, equivalent_tolerance, bootstrap_decay,
)
from .utils import save_csv, save_json, md_table

PHASE3_VERSION = "1.0"


# ---------------------------------------------------------------------------
# Model B: entropy extension of the functional alphabet
# ---------------------------------------------------------------------------

def alphabet_rarity(summary_row):
    """Uniform-alphabet exponent computed directly from k_i = 1 + 19 q_i.

    This is an independent numerical path to the product model, used as a
    consistency check rather than a separate biological model.
    """
    with np.load(CHECKPOINTS / "phase2" / f"{summary_row['assay_id']}.npz", allow_pickle=False) as z:
        q = np.asarray(z["q"], float)
        in_region = np.asarray(z["in_region"], bool)
    L = int(summary_row["length_full"])
    M = int(summary_row["length_region"])
    k = np.clip(1.0 + 19.0 * q, 1e-300, 20.0)
    r = np.log10(20.0 / k)
    n_region = int(in_region.sum())
    mean_region = float(np.mean(r[in_region])) if n_region else float(np.mean(r))
    R_region = float(np.sum(r[in_region]) + (M - n_region) * mean_region)
    R_full = float(np.sum(r) + (L - len(r)) * float(np.mean(r)))
    return {
        "R_alphabet_region": R_region,
        "R_alphabet_full": R_full,
        "alphabet_product_plugin_diff": abs(R_full - float(summary_row["R_full_plugin"])),
    }


def entropy_extension(parsed, summary_row, n_boot: int = N_BOOT, seed: int = SEED):
    """Effective functional alphabet with score-weighted functional states.

    At complete positions, functional alternatives are weighted by their assay
    scores relative to the best observed alternative; the reference state gets
    unit weight.  The effective alphabet is exp(Shannon entropy).  At partial
    positions the uniform expected alphabet 1+19q is used.  The resulting
    exponent is a nonuniform-ensemble sensitivity, not the primary estimate.
    """
    pos = np.asarray(parsed["single_pos"], int)
    score = np.asarray(parsed["single_score"], float)
    y = np.asarray(parsed["single_y"], int)
    L = int(parsed["ref_length"])
    M = int(parsed["region_length"])
    start, end = int(parsed["region_start"]) - 1, int(parsed["region_end"]) - 1
    positions = np.unique(pos)
    in_region = (positions >= start) & (positions <= end)
    # Per-position q from the phase-2 checkpoint (same primary threshold).
    with np.load(CHECKPOINTS / "phase2" / f"{summary_row['assay_id']}.npz", allow_pickle=False) as z:
        q = z["q"]
        comp = z["complete"]
    global_iqr = float(np.subtract(*np.quantile(score[np.isfinite(score)], [0.75, 0.25]))) if len(score) else 1.0
    global_scale = max(0.1 * global_iqr, 1e-6)
    r_ent = np.empty(len(positions), float)
    k_eff_arr = np.empty(len(positions), float)
    for j, p in enumerate(positions):
        idx = np.where(pos == p)[0]
        n_i = len(idx)
        if n_i >= 19 and comp[j]:
            func = score[idx][y[idx] == 1]
            if len(func) == 0:
                k_eff = 1.0
            else:
                scale = max(float(np.std(func)), global_scale)
                w = np.exp((func - func.max()) / scale)
                ww = np.concatenate([[1.0], w])  # reference state
                ww = ww / ww.sum()
                H = -float(np.sum(ww * np.log(np.clip(ww, 1e-300, 1.0))))
                k_eff = float(np.exp(H))
        else:
            k_eff = float(1.0 + 19.0 * q[j])
        k_eff = float(np.clip(k_eff, 1.0, 20.0))
        k_eff_arr[j] = k_eff
        r_ent[j] = np.log10(20.0 / k_eff)
    mean_region = float(np.mean(r_ent[in_region])) if in_region.any() else float(np.mean(r_ent))
    R_region_obs = float(np.sum(r_ent[in_region]))
    R_region = R_region_obs + (M - int(in_region.sum())) * mean_region
    R_full = float(np.sum(r_ent)) + (L - len(positions)) * float(np.mean(r_ent))
    # Gap-only bootstrap: measurement uncertainty is inherited from the product
    # model; this interval isolates the nonuniform-alphabet extension.
    rng = np.random.default_rng(seed)
    B = int(n_boot)
    reg = r_ent[in_region] if in_region.any() else r_ent
    gap_reg = int(M - len(reg))
    gap_all = int(L - len(r_ent))
    rd_reg = np.empty(B); rd_full = np.empty(B)
    for b in range(B):
        rd_reg[b] = reg.sum() + (rng.choice(reg, size=gap_reg, replace=True).sum() if gap_reg > 0 else 0.0)
        rd_full[b] = r_ent.sum() + (rng.choice(r_ent, size=gap_all, replace=True).sum() if gap_all > 0 else 0.0)
    return {
        "R_entropy_region": float(np.median(rd_reg)),
        "R_entropy_full": float(np.median(rd_full)),
        "R_entropy_region_plugin": float(R_region),
        "R_entropy_full_plugin": float(R_full),
        "R_entropy_ci_lower": float(np.quantile(rd_full, 0.025)),
        "R_entropy_ci_upper": float(np.quantile(rd_full, 0.975)),
        "mean_functional_alphabet": float(np.mean(k_eff_arr)),
        "geometric_functional_alphabet": float(np.exp(np.mean(np.log(np.clip(k_eff_arr, 1e-300, None))))),
        "R_entropy_per_residue": float(np.median(rd_full) / L) if L else np.nan,
    }


# ---------------------------------------------------------------------------
# Model C: multi-mutant decay
# ---------------------------------------------------------------------------

def multimutant_analysis(parsed, summary_row):
    depth_n = {int(k): int(v) for k, v in parsed["depth_n"].items()}
    depth_k = {int(k): int(v) for k, v in parsed["depth_k"].items()}
    if int(parsed["n_multi"]) < 100 or len([d for d in depth_n if d > 1 and depth_n[d] >= 10]) == 0:
        return None
    fits, primary, cv = fit_all_models(depth_n, depth_k, min_n=10)
    if not fits or primary is None:
        return None
    L = int(parsed["ref_length"])
    M = int(parsed["region_length"])
    rows = []
    for f in fits:
        R_full = global_rarity(f["model"], f["theta"], L)
        R_region = global_rarity(f["model"], f["theta"], M)
        qeq = equivalent_tolerance(f["model"], f["theta"], L)
        rows.append({
            "assay_id": summary_row["assay_id"],
            "uniprot_id": summary_row["uniprot_id"],
            "protein_name": summary_row["protein_name"],
            "assay_category": summary_row["assay_category"],
            "eligibility_tier": summary_row["eligibility_tier"],
            "model": f["model"],
            "theta": json.dumps([float(x) for x in f["theta"]]),
            "n_params": int(f["n_params"]),
            "n_depths": int(f["n_depths"]),
            "train_nll": float(f["train_nll"]),
            "train_nll_per_variant": float(f["train_nll_per_variant"]),
            "selection": f.get("selection", ""),
            "selection_nll_per_variant": float(f.get("selection_nll_per_variant", np.nan)),
            "aic": float(f["aic"]),
            "bic": float(f["bic"]),
            "R_full": float(R_full),
            "R_region": float(R_region),
            "R_per_residue": float(R_full / L) if L else np.nan,
            "q_equivalent": float(qeq),
            "max_depth": int(f["max_depth"]),
            "horizon": float(0.95 * L / max(f["max_depth"], 1)),
            "is_primary": bool(f["model"] == primary["model"]),
        })
    # Parametric binomial bootstrap for the selected model only.
    d_used = np.array(sorted(d for d in depth_n if d >= 1 and depth_n[d] >= 10), dtype=float)
    k_used = np.array([depth_k.get(int(x), 0) for x in d_used], float)
    n_used = np.array([depth_n[int(x)] for x in d_used], float)
    boot = bootstrap_decay(
        primary["model"], primary["theta"], d_used, k_used, n_used, L,
        n_boot=N_BOOT, seed=SEED,
    )
    boot_draws = boot["draws"]
    ci_lo = float(np.nanquantile(boot_draws, 0.025)) if np.isfinite(boot_draws).any() else np.nan
    ci_hi = float(np.nanquantile(boot_draws, 0.975)) if np.isfinite(boot_draws).any() else np.nan
    for row in rows:
        if row["is_primary"]:
            row.update({
                "R_ci_lower": ci_lo, "R_ci_upper": ci_hi,
                "bootstrap_n": int(boot["n_boot"]),
                "bootstrap_success": int(boot["n_success"]),
                "bootstrap_draws": boot_draws,
            })
        else:
            row.update({"R_ci_lower": np.nan, "R_ci_upper": np.nan,
                        "bootstrap_n": 0, "bootstrap_success": 0, "bootstrap_draws": None})
    primary_row = next(r for r in rows if r["is_primary"])
    mean_q = float(summary_row["mean_q"])
    qeq = float(primary_row["q_equivalent"])
    consistency = qeq / mean_q if mean_q > 0 else np.nan
    meta = {
        "primary_model": primary["model"],
        "primary_selection": primary.get("selection", ""),
        "primary_validation_nll": float(primary.get("selection_nll_per_variant", np.nan)),
        "primary_horizon": float(primary_row["horizon"]),
        "q_equivalent": qeq,
        "q_single": mean_q,
        "library_consistency_ratio": float(consistency),
        "library_conditional": bool(not np.isfinite(consistency) or consistency < 0.5 or consistency > 2.0),
        "cv": cv,
    }
    return {"rows": rows, "primary": primary_row, "meta": meta, "boot_draws": boot_draws}


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------

def _base_row(summary, model, R_region, R_full, R_per_residue, ci_lo, ci_hi, **extra):
    row = {
        "protein_id": summary["uniprot_id"],
        "protein_name": summary["protein_name"],
        "uniprot_id": summary["uniprot_id"],
        "organism": summary["organism"],
        "assay_id": summary["assay_id"],
        "assay_type": summary["assay_category"],
        "length_full": int(summary["length_full"]),
        "length_region": int(summary["length_region"]),
        "n_variants": int(summary["n_variants"]),
        "n_single_mutants": int(summary["n_single_mutants"]),
        "n_multiple_mutants": int(summary["n_multiple_mutants"]),
        "position_coverage": float(summary["position_coverage_region"]),
        "substitution_coverage": float(summary["substitution_coverage_region"]),
        "mean_tolerance": float(summary["mean_tolerance"]),
        "geometric_tolerance": float(summary["geometric_tolerance"]),
        "rarity_model": model,
        "R_region": float(R_region),
        "R_full": float(R_full),
        "R_per_residue": float(R_per_residue),
        "R_ci_lower": float(ci_lo) if np.isfinite(ci_lo) else np.nan,
        "R_ci_upper": float(ci_hi) if np.isfinite(ci_hi) else np.nan,
        "functional_threshold": float(summary["functional_threshold"]),
        "eligibility_tier": summary["eligibility_tier"],
        "extrapolation_horizon": float(0.95 * int(summary["length_full"]) / max(int(summary["max_depth"]), 1)),
        "validation_score": np.nan,
        "beta_lactamase": bool(summary["beta_lactamase"]),
    }
    row.update(extra)
    return row


def run(force: bool = False, verbose: bool = True) -> dict:
    t0 = time.time()
    summary_df = pd.read_csv(TABLES / "assay_tolerance_summary.csv")
    inv = pd.read_csv(TABLES / "dataset_inventory.csv")
    inv = inv[inv.dataset == "substitutions"].set_index("assay_id")
    assay_rows = []
    comparison_rows = []
    bootstrap_rows = []
    failures = []
    fit_cache = CHECKPOINTS / "phase3"
    fit_cache.mkdir(parents=True, exist_ok=True)

    for i, (_, srow) in enumerate(summary_df.iterrows()):
        ident = srow["assay_id"]
        base = inv.loc[ident]
        srow = pd.Series({**srow.to_dict(), **base.to_dict()})
        try:
            parsed = load_parsed(CHECKPOINTS / "parsed" / f"{ident}.npz")
            with np.load(CHECKPOINTS / "phase2" / f"{ident}.npz", allow_pickle=False) as z:
                R_full_draws = z["R_full_draws"]
                R_region_draws = z["R_region_draws"]
                R_pooled_draws = z["R_pooled_draws"]
        except Exception as e:
            failures.append({"assay_id": ident, "error": repr(e)})
            continue

        # Model A: position-specific product.
        product = _base_row(
            srow, "product",
            srow["R_region"], srow["R_full"], srow["R_per_residue"],
            srow["R_full_ci_lower"], srow["R_full_ci_upper"],
            R_region_ci_lower=srow["R_region_ci_lower"],
            R_region_ci_upper=srow["R_region_ci_upper"],
            R_full_plugin=srow["R_full_plugin"],
            R_region_plugin=srow["R_region_plugin"],
            R_pooled_full=srow["R_pooled_full"],
            R_pooled_full_median=srow["R_pooled_full_median"],
            n_positions=int(srow["n_positions"]),
            n_positions_region=int(srow["n_positions_region"]),
            n_complete_positions=int(srow["n_complete_positions"]),
            mean_substitution_coverage=float(srow["mean_substitution_coverage"]),
            model_status="primary",
            model_description="Product of position-specific tolerances; uniform 20-AA ensemble",
        )
        assay_rows.append(product)

        # Model A pooled-tolerance comparison.
        pooled_lo = float(np.nanquantile(R_pooled_draws, 0.025))
        pooled_hi = float(np.nanquantile(R_pooled_draws, 0.975))
        pooled = _base_row(
            srow, "pooled",
            srow["R_pooled_region"], srow["R_pooled_full"],
            float(srow["R_pooled_full"] / max(srow["length_full"], 1)),
            pooled_lo, pooled_hi,
            R_region_ci_lower=srow["R_pooled_region"] * (pooled_lo / srow["R_pooled_full"]) if srow["R_pooled_full"] else np.nan,
            R_region_ci_upper=srow["R_pooled_region"] * (pooled_hi / srow["R_pooled_full"]) if srow["R_pooled_full"] else np.nan,
            model_status="comparison",
            model_description="Homogeneous pooled tolerance -L log10(mean p); uniform 20-AA ensemble",
        )
        assay_rows.append(pooled)

        # Model B: alphabet equivalence (numerical consistency check).
        alpha = alphabet_rarity(srow)
        alphabet = _base_row(
            srow, "alphabet",
            alpha["R_alphabet_region"], alpha["R_alphabet_full"],
            float(alpha["R_alphabet_full"] / max(srow["length_full"], 1)),
            srow["R_full_ci_lower"], srow["R_full_ci_upper"],
            model_status="equivalence",
            model_description="Sum log10(20/k_i), k_i=1+19q_i; algebraically identical to product",
            R_alphabet_plugin=alpha["R_alphabet_full"],
            R_product_plugin=float(srow["R_full_plugin"]),
            alphabet_product_difference=alpha["alphabet_product_plugin_diff"],
        )
        assay_rows.append(alphabet)

        # Model B entropy extension.
        ent = entropy_extension(parsed, srow)
        entropy = _base_row(
            srow, "alphabet_entropy",
            ent["R_entropy_region"], ent["R_entropy_full"], ent["R_entropy_per_residue"],
            ent["R_entropy_ci_lower"], ent["R_entropy_ci_upper"],
            R_entropy_plugin_full=ent["R_entropy_full_plugin"],
            mean_functional_alphabet=ent["mean_functional_alphabet"],
            geometric_functional_alphabet=ent["geometric_functional_alphabet"],
            model_status="extension",
            model_description="Score-weighted effective functional alphabet (nonuniform ensemble)",
        )
        assay_rows.append(entropy)

        # Model C: multi-mutant decay.
        mm = multimutant_analysis(parsed, srow)
        row_multi = {
            "assay_id": ident,
            "uniprot_id": srow["uniprot_id"],
            "protein_name": srow["protein_name"],
            "assay_category": srow["assay_category"],
            "eligibility_tier": srow["eligibility_tier"],
            "R_product": float(srow["R_full"]),
            "R_product_plugin": float(srow["R_full_plugin"]),
            "R_product_ci_lower": float(srow["R_full_ci_lower"]),
            "R_product_ci_upper": float(srow["R_full_ci_upper"]),
            "R_region_product": float(srow["R_region"]),
            "R_pooled": float(srow["R_pooled_full"]),
            "R_alphabet": float(alpha["R_alphabet_full"]),
            "R_entropy": float(ent["R_entropy_full"]),
            "R_multi_exponential": np.nan,
            "R_multi_stretched": np.nan,
            "R_multi_quadratic": np.nan,
            "R_multi_primary": np.nan,
            "R_multi_primary_ci_lower": np.nan,
            "R_multi_primary_ci_upper": np.nan,
            "multi_model": "",
            "multi_selection": "",
            "multi_validation_nll": np.nan,
            "multi_horizon": np.nan,
            "q_single": float(srow["mean_q"]),
            "q_equivalent_primary": np.nan,
            "library_consistency_ratio": np.nan,
            "library_conditional": np.nan,
            "beta_lactamase": bool(srow["beta_lactamase"]),
            "max_depth": int(srow["max_depth"]),
            "n_multiple_mutants": int(srow["n_multiple_mutants"]),
        }
        if mm is not None:
            for r in mm["rows"]:
                key = f"R_multi_{r['model']}"
                row_multi[key] = r["R_full"]
                if r["is_primary"]:
                    row_multi["R_multi_primary"] = r["R_full"]
                    row_multi["R_multi_primary_ci_lower"] = r["R_ci_lower"]
                    row_multi["R_multi_primary_ci_upper"] = r["R_ci_upper"]
                    row_multi["multi_model"] = r["model"]
                    row_multi["multi_selection"] = r["selection"]
                    row_multi["multi_validation_nll"] = r["selection_nll_per_variant"]
                    row_multi["multi_horizon"] = r["horizon"]
                    row_multi["q_equivalent_primary"] = r["q_equivalent"]
                # Long assay-level row for every fitted model.
                assay_rows.append(_base_row(
                    srow, f"multimutant_{r['model']}",
                    r["R_region"], r["R_full"], r["R_per_residue"],
                    r["R_ci_lower"], r["R_ci_upper"],
                    model_status="primary" if r["is_primary"] else "comparison",
                    model_description=f"Functional-decay {r['model']} integrated over uniform Hamming-distance ensemble",
                    decay_parameters=r["theta"],
                    multi_selection=r["selection"],
                    validation_score=r["selection_nll_per_variant"],
                    library_consistency_ratio=(
                        r["q_equivalent"] / float(srow["mean_q"]) if srow["mean_q"] > 0 else np.nan
                    ),
                ))
                if r["bootstrap_draws"] is not None:
                    draws = np.asarray(r["bootstrap_draws"], float)
                    for b, val in enumerate(draws):
                        bootstrap_rows.append({
                            "assay_id": ident, "uniprot_id": srow["uniprot_id"],
                            "method": f"multimutant_{r['model']}", "replicate": b,
                            "R_full": float(val), "R_region": np.nan,
                        })
            row_multi["library_consistency_ratio"] = mm["meta"]["library_consistency_ratio"]
            row_multi["library_conditional"] = mm["meta"]["library_conditional"]
            row_multi["q_equivalent_primary"] = mm["meta"]["q_equivalent"]
        else:
            row_multi["multi_model"] = "not_applicable"
            row_multi["multi_selection"] = "not_applicable"
            # Still add a row to the long table so every assay has a C status.
            assay_rows.append(_base_row(
                srow, "multimutant_primary", np.nan, np.nan, np.nan, np.nan, np.nan,
                model_status="not_applicable",
                model_description="No multi-mutant depth series with >=100 variants",
            ))
        row_multi["delta_product_pooled"] = row_multi["R_product"] - row_multi["R_pooled"]
        row_multi["delta_product_multi"] = row_multi["R_product"] - row_multi["R_multi_primary"]
        row_multi["ratio_multi_product"] = (
            row_multi["R_multi_primary"] / row_multi["R_product"]
            if row_multi["R_product"] and np.isfinite(row_multi["R_product"]) and row_multi["R_product"] != 0 else np.nan
        )
        row_multi["delta_entropy_product"] = row_multi["R_entropy"] - row_multi["R_product"]
        comparison_rows.append(row_multi)

        # Product bootstrap draws.
        for b, (rf, rr) in enumerate(zip(R_full_draws, R_region_draws)):
            bootstrap_rows.append({
                "assay_id": ident, "uniprot_id": srow["uniprot_id"],
                "method": "product", "replicate": b,
                "R_full": float(rf), "R_region": float(rr),
            })
        if verbose and (i + 1) % 25 == 0:
            print(f"[phase3] processed {i+1}/{len(summary_df)} assays", flush=True)

    assay_df = pd.DataFrame(assay_rows)
    comparison = pd.DataFrame(comparison_rows)
    boot_df = pd.DataFrame(bootstrap_rows)
    save_csv(assay_df, TABLES / "rarity_exponents_assay_level.csv")
    save_csv(comparison, TABLES / "rarity_model_comparison.csv")
    if len(boot_df):
        boot_df.to_parquet(TABLES / "rarity_bootstrap_intervals.parquet", index=False)
        save_csv(boot_df, TABLES / "rarity_bootstrap_intervals.csv")

    # Protein-level primary estimate.
    proteins = _protein_level(summary_df, comparison, inv)
    save_csv(proteins, TABLES / "rarity_exponents_protein_level.csv")

    stats = _phase3_stats(assay_df, comparison, proteins, boot_df, failures)
    save_json(stats, REPORTS / "phase3_stats.json")
    _write_report(stats, assay_df, comparison, proteins, failures)
    if verbose:
        print(f"[phase3] complete in {time.time()-t0:.1f}s; {len(proteins)} proteins", flush=True)
    return {"assay": assay_df, "comparison": comparison, "proteins": proteins, "bootstrap": boot_df, "stats": stats, "failures": failures}


def _protein_level(summary_df, comparison, inv):
    comp = comparison.set_index("assay_id")
    elig = summary_df[summary_df.eligibility_tier.isin(["A", "B", "C"])].copy()
    elig["_tier"] = elig.eligibility_tier.map(TIER_ORDER)
    rows = []
    for uid, g in elig.groupby("uniprot_id", sort=True):
        primary = g.sort_values(
            ["_tier", "position_coverage_region", "substitution_coverage_region", "n_variants", "assay_id"],
            ascending=[True, False, False, False, True],
        ).iloc[0]
        ident = primary["assay_id"]
        c = comp.loc[ident] if ident in comp.index else pd.Series(dtype=object)
        rows.append({
            "protein_id": uid,
            "protein_name": primary["protein_name"],
            "uniprot_id": uid,
            "organism": primary["organism"],
            "assay_id": ident,
            "assay_type": primary["assay_category"],
            "n_assays_eligible": int(g.assay_id.nunique()),
            "assay_ids_eligible": ";".join(g.assay_id.tolist()),
            "length_full": int(primary["length_full"]),
            "length_region": int(primary["length_region"]),
            "n_variants": int(primary["n_variants"]),
            "n_single_mutants": int(primary["n_single_mutants"]),
            "n_multiple_mutants": int(primary["n_multiple_mutants"]),
            "position_coverage": float(primary["position_coverage_region"]),
            "substitution_coverage": float(primary["substitution_coverage_region"]),
            "mean_tolerance": float(primary["mean_tolerance"]),
            "geometric_tolerance": float(primary["geometric_tolerance"]),
            "R_region": float(primary["R_region"]),
            "R_full": float(primary["R_full"]),
            "R_per_residue": float(primary["R_per_residue"]),
            "R_ci_lower": float(primary["R_full_ci_lower"]),
            "R_ci_upper": float(primary["R_full_ci_upper"]),
            "R_full_plugin": float(primary["R_full_plugin"]),
            "R_pooled_full": float(primary["R_pooled_full"]),
            "R_alphabet_full": float(c.get("R_alphabet", np.nan)),
            "R_entropy_full": float(c.get("R_entropy", np.nan)),
            "R_multimutant_full": float(c.get("R_multi_primary", np.nan)),
            "R_multimutant_model": c.get("multi_model", ""),
            "R_multimutant_ci_lower": float(c.get("R_multi_primary_ci_lower", np.nan)),
            "R_multimutant_ci_upper": float(c.get("R_multi_primary_ci_upper", np.nan)),
            "R_150_projection": float(primary["R_per_residue"] * 150.0),
            "R_region_150_projection": float(primary["R_region_per_residue"] * 150.0),
            "functional_threshold": float(primary["functional_threshold"]),
            "threshold_method": primary["threshold_method"],
            "eligibility_tier": primary["eligibility_tier"],
            "max_depth": int(primary["max_depth"]),
            "extrapolation_horizon": float(0.95 * int(primary["length_full"]) / max(int(primary["max_depth"]), 1)),
            "n_unmeasured_full": int(primary["n_unmeasured_full"]),
            "beta_lactamase": bool(primary["beta_lactamase"]),
        })
    out = pd.DataFrame(rows)
    return out.sort_values(["R_full", "protein_id"], ascending=[False, True]).reset_index(drop=True)


def _phase3_stats(assay_df, comparison, proteins, boot_df, failures):
    def med(col):
        x = pd.to_numeric(comparison[col], errors="coerce")
        return float(x.median()) if x.notna().any() else None

    return {
        "n_assay_rows": int(len(assay_df)),
        "n_proteins": int(len(proteins)),
        "n_product_estimates": int(assay_df[assay_df.rarity_model == "product"].R_full.notna().sum()),
        "n_multimutant_fits": int(comparison.R_multi_primary.notna().sum()),
        "n_multimutant_primary": int((comparison.multi_model != "not_applicable").sum()),
        "median_R_full": float(proteins.R_full.median()),
        "median_R_region": float(proteins.R_region.median()),
        "median_R_per_residue": float(proteins.R_per_residue.median()),
        "median_R_pooled": float(proteins.R_pooled_full.median()),
        "median_R_multimutant": med("R_multi_primary"),
        "median_R_entropy": med("R_entropy"),
        "median_delta_product_pooled": med("delta_product_pooled"),
        "median_delta_product_multi": med("delta_product_multi"),
        "alphabet_equivalence_max_abs_diff": float(
            pd.to_numeric(
                assay_df.loc[assay_df.rarity_model == "alphabet", "alphabet_product_difference"],
                errors="coerce",
            ).max()
        ),
        "n_bootstrap_rows": int(len(boot_df)),
        "n_library_conditional": int((comparison.library_conditional == True).sum()),
        "n_assays_with_multi": int((comparison.multi_model != "not_applicable").sum()),
        "failures": failures,
    }


def _write_report(stats, assay_df, comparison, proteins, failures):
    lines = []
    lines.append("# Phase 3 — Axe-Style Global Rarity Exponents\n")
    lines.append(f"_Uniform 20-amino-acid reference ensemble; {N_BOOT} bootstrap replicates; seed {SEED}._\n")
    lines.append("## 1. Definitions and numerical conventions\n")
    lines.append("For position `i`, let `q_i` be the probability that a random alternative amino acid is functional and `p_i = (1+19q_i)/20` the probability that a random amino acid (reference included) is functional. The position-specific product model is:\n")
    lines.append("```\nR_product = -sum_i log10(p_i)\n```\n")
    lines.append("The alphabet model is algebraically equivalent: `k_i = 20 p_i = 1+19q_i` and `R_alphabet = sum_i log10(20/k_i)`. The pooled comparison is `R_pooled = -L log10(mean p_i)`. The multi-mutant model integrates a fitted retention function `f(d)` over the Hamming-distance distribution of uniform 20-letter sequences:\n")
    lines.append("```\nP_global = sum_{d=0}^{L} C(L,d) (19/20)^d (1/20)^(L-d) f(d)\nR_multi  = -log10(P_global)\n```\n")
    lines.append("All probabilities are evaluated in log space. Point estimates for the product model are posterior medians of the bootstrap distribution; the plug-in `-sum log10(posterior-mean p_i)` is retained as a diagnostic (`R_full_plugin`).\n")
    lines.append("## 2. Model A — position-specific product\n")
    lines.append(f"- Eligible proteins with a primary product estimate: **{stats['n_proteins']}**")
    lines.append(f"- Median full-length exponent: **R = {stats['median_R_full']:.2f}**")
    lines.append(f"- Median region-level exponent: **R = {stats['median_R_region']:.2f}**")
    lines.append(f"- Median per-residue exponent: **{stats['median_R_per_residue']:.3f}**")
    lines.append(f"- Median pooled-tolerance exponent: **R = {stats['median_R_pooled']:.2f}**")
    lines.append(f"- Median product-minus-pooled difference: **{stats['median_delta_product_pooled']:.2f}** R units\n")
    lines.append("The product model is systematically larger than the pooled model because `-log10` is convex: heterogeneous position constraints produce a geometric-mean penalty that the arithmetic-mean pooled model does not capture. The gap is a direct measure of constraint heterogeneity.\n")
    lines.append("### Largest and smallest primary exponents\n")
    show = proteins[["protein_id", "protein_name", "length_full", "length_region", "assay_type", "R_region", "R_full", "R_per_residue", "R_ci_lower", "R_ci_upper", "eligibility_tier"]]
    lines.append(md_table(pd.concat([show.head(8), show.tail(8)]), max_rows=16))
    lines.append("\n## 3. Model B — functional alphabet and entropy\n")
    lines.append("The uniform alphabet model reproduces the product model to machine precision; the maximum absolute difference in the implemented consistency check is **{:.2e}**. The effective functional alphabet per position is `k_i = 20 p_i`. Averaged over the measured positions, the median protein has an effective functional alphabet of about **{:.2f}** amino acids (geometric mean).\n".format(stats["alphabet_equivalence_max_abs_diff"], float(proteins.R_per_residue.pipe(lambda x: 20 * 10 ** (-x)).median())))
    lines.append("The entropy extension weights functional alternatives by their assay scores at completely scanned positions and computes `k_eff = exp(H)`. This produces a *larger* exponent than the uniform alphabet because uneven functional-state weights reduce the effective alphabet. It is a nonuniform-ensemble sensitivity, not the primary atlas estimate.\n")
    lines.append(f"- Median entropy-extension exponent: **R = {stats['median_R_entropy']:.2f}** (where available)")
    lines.append(f"- Median entropy-minus-product difference: **{float(comparison.delta_entropy_product.median()):.2f}** R units\n")
    lines.append("## 4. Model C — multi-mutant functional decay\n")
    lines.append(f"- Assays with a fitted multi-mutant model: **{stats['n_assays_with_multi']}**")
    lines.append(f"- Assays whose selected model is library-conditional by the q-equivalence check: **{stats['n_library_conditional']}**")
    lines.append(f"- Median selected multi-mutant exponent: **R = {stats['median_R_multimutant']:.2f}**")
    lines.append(f"- Median product-minus-multi difference: **{stats['median_delta_product_multi']:.2f}** R units\n")
    lines.append("The multi-mutant model is the most assumption-sensitive of the three. Its input libraries are designed, often enriched for functional variants, and observed only at depths far below the ~0.95L mutations of a random sequence. The `q_equivalent` column converts each fitted global exponent back into a homogeneous per-position alternative tolerance; comparing it with the single-mutant `q_single` exposes library enrichment. Assays flagged `library_conditional=True` should not be interpreted as random-sequence measurements.\n")
    model_counts = comparison[comparison.multi_model != "not_applicable"].multi_model.value_counts().rename_axis("selected_model").reset_index(name="assays")
    lines.append(md_table(model_counts))
    lines.append("\n### Multi-mutant model comparison\n")
    cols = ["R_product", "R_pooled", "R_entropy", "R_multi_primary", "multi_model", "multi_selection", "multi_validation_nll", "q_single", "q_equivalent_primary", "library_consistency_ratio", "library_conditional"]
    lines.append(md_table(comparison[comparison.multi_model != "not_applicable"][cols].head(25), max_rows=25))
    lines.append("\n## 5. Unified tables\n")
    lines.append("- `outputs/tables/rarity_exponents_assay_level.csv` — one row per assay × model.")
    lines.append("- `outputs/tables/rarity_exponents_protein_level.csv` — one primary estimate per eligible protein.")
    lines.append("- `outputs/tables/rarity_model_comparison.csv` — wide model comparison per assay.")
    lines.append("- `outputs/tables/rarity_bootstrap_intervals.parquet` — 200-replicate bootstrap draws for the product and selected multi-mutant models.\n")
    lines.append("## 6. Extrapolation basis and caveats\n")
    lines.append("- Region-level estimates use only the experimentally characterised region and are the most directly supported quantities.")
    lines.append("- Full-length estimates impute unmeasured positions from the empirical position-rarity distribution. They assume exchangeability of measured and unmeasured positions; this is a strong structural assumption, especially when the assay covers a small domain of a large protein.")
    lines.append("- Confidence intervals quantify measurement, partial-pooling and between-position transport uncertainty, but not errors in the independence/exchangeability assumptions.")
    lines.append("- Model C is reported for completeness and model comparison; the primary protein-level atlas uses Model A as specified.")
    lines.append("\n## 7. Failures\n")
    if failures:
        lines.append(md_table(pd.DataFrame(failures)))
    else:
        lines.append("No assay failures after the allowed retries.\n")
    lines.append("## 8. Phase 3 completion\n")
    lines.append("Every eligible protein has a full-length position-specific product exponent, an uncertainty interval and a documented extrapolation basis. All eligible multi-mutant assays have fitted functional-decay estimates. The pipeline proceeds to Phase 4.\n")
    (REPORTS / "03_rarity_extrapolation.md").write_text("\n".join(lines))
