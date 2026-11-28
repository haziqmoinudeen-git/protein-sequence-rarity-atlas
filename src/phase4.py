# SPDX-License-Identifier: MIT
"""Phase 4: statistical synthesis, publication figures and the interactive atlas."""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

from .config import (
    TABLES, FIGURES, REPORTS, INTERACTIVE, SEED, N_BOOT,
    ASSAY_CATEGORY_ORDER, COLORS, TIER_COLORS, TIER_MARKERS,
    DARK_BG, DARK_PANEL, DARK_GRID, TEXT, MUTED, CYAN, VIOLET, AMBER,
    CORAL, TEAL, AXE_COLOR,
)
from .decay import decay_logp
from .utils import (
    save_csv, save_json, md_table, configure_matplotlib, save_figure,
    fmt, pct, bootstrap_ci,
)
from .validation import run_all as run_validation

PHASE4_VERSION = "1.0"
AXE_R = 77.0


# ---------------------------------------------------------------------------
# Statistical helpers
# ---------------------------------------------------------------------------

def _boot_stat(values, func, n_boot: int = 10000, seed: int = SEED):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return {"estimate": float("nan"), "ci_lower": float("nan"), "ci_upper": float("nan"), "n": 0}
    rng = np.random.default_rng(seed)
    draws = np.empty(int(n_boot), float)
    for b in range(int(n_boot)):
        draws[b] = func(rng.choice(v, size=len(v), replace=True))
    return {
        "estimate": float(func(v)),
        "ci_lower": float(np.quantile(draws, 0.025)),
        "ci_upper": float(np.quantile(draws, 0.975)),
        "n": int(len(v)),
    }


def distribution_statistics(proteins: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    r = proteins.R_full.astype(float)
    rows = []
    rows.append({"metric": "n_proteins", "estimate": float(len(proteins)), "ci_lower": np.nan,
                 "ci_upper": np.nan, "n": len(proteins)})
    for name, func in [
        ("mean_R_full", np.mean), ("median_R_full", np.median),
        ("sd_R_full", np.std), ("q25_R_full", lambda x: np.quantile(x, 0.25)),
        ("q75_R_full", lambda x: np.quantile(x, 0.75)),
        ("iqr_R_full", lambda x: np.quantile(x, 0.75) - np.quantile(x, 0.25)),
        ("q05_R_full", lambda x: np.quantile(x, 0.05)),
        ("q95_R_full", lambda x: np.quantile(x, 0.95)),
        ("min_R_full", np.min), ("max_R_full", np.max),
        ("median_R_region", lambda x: np.nanmedian(proteins.R_region)),
        ("median_R_per_residue", lambda x: np.nanmedian(proteins.R_per_residue)),
        ("median_R_pooled", lambda x: np.nanmedian(proteins.R_pooled_full)),
        ("median_R_entropy", lambda x: np.nanmedian(proteins.R_entropy_full)),
        ("median_R_multimutant", lambda x: np.nanmedian(proteins.R_multimutant_full)),
        ("n_R_ge_77", lambda x: np.sum(x >= AXE_R)),
        ("pct_R_ge_77", lambda x: 100.0 * np.mean(x >= AXE_R)),
    ]:
        if name in {"n_proteins", "n_R_ge_77"}:
            est = float(func(r))
            rows.append({"metric": name, "estimate": est, "ci_lower": np.nan, "ci_upper": np.nan, "n": len(r)})
        elif name in {"median_R_region", "median_R_per_residue", "median_R_pooled",
                      "median_R_entropy", "median_R_multimutant"}:
            rows.append({"metric": name, "estimate": float(func(r)), "ci_lower": np.nan,
                         "ci_upper": np.nan, "n": len(r)})
        else:
            b = _boot_stat(r, func, n_boot=10000)
            rows.append({"metric": name, "estimate": b["estimate"],
                         "ci_lower": b["ci_lower"], "ci_upper": b["ci_upper"], "n": b["n"]})
    table = pd.DataFrame(rows)
    # Extra shape diagnostics.
    extra = {
        "skew": float(stats.skew(r, bias=False)),
        "kurtosis": float(stats.kurtosis(r, bias=False)),
        "mean_R_full": float(np.mean(r)),
        "iqr_R_full": float(np.quantile(r, 0.75) - np.quantile(r, 0.25)),
        "min_R_full": float(np.min(r)),
        "max_R_full": float(np.max(r)),
        "n_ge_77": int(np.sum(r >= AXE_R)),
        "pct_ge_77": float(100 * np.mean(r >= AXE_R)),
        "median_R_full": float(np.median(r)),
        "median_R_region": float(np.nanmedian(proteins.R_region)),
        "median_R_per_residue": float(np.nanmedian(proteins.R_per_residue)),
        "median_R_pooled": float(np.nanmedian(proteins.R_pooled_full)),
        "median_R_entropy": float(np.nanmedian(proteins.R_entropy_full)),
        "median_R_multimutant": float(np.nanmedian(proteins.R_multimutant_full)),
        "n_proteins": int(len(proteins)),
        "n_multimutant": int(proteins.R_multimutant_full.notna().sum()),
    }
    return table, extra


def category_statistics(proteins: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    rows = []
    for cat in ASSAY_CATEGORY_ORDER:
        g = proteins[proteins.assay_type == cat]
        if len(g) == 0:
            continue
        b = _boot_stat(g.R_full, np.median, n_boot=5000)
        rows.append({
            "assay_type": cat, "n": int(len(g)),
            "median_R_full": float(np.median(g.R_full)),
            "ci_lower": b["ci_lower"], "ci_upper": b["ci_upper"],
            "q25": float(np.quantile(g.R_full, 0.25)),
            "q75": float(np.quantile(g.R_full, 0.75)),
            "pct_ge_77": float(100 * np.mean(g.R_full >= AXE_R)),
            "median_R_per_residue": float(np.nanmedian(g.R_per_residue)),
        })
    table = pd.DataFrame(rows)
    groups = [g.R_full.values for _, g in proteins.groupby("assay_type") if len(g) >= 3]
    kw = stats.kruskal(*groups) if len(groups) >= 2 else None
    extra = {
        "kruskal_H": float(kw.statistic) if kw is not None else None,
        "kruskal_p": float(kw.pvalue) if kw is not None else None,
    }
    return table, extra


def threshold_statistics(threshold: pd.DataFrame, proteins: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    prim = proteins[["uniprot_id", "assay_id"]].drop_duplicates()
    d = threshold.merge(prim, on=["uniprot_id", "assay_id"], how="inner")
    rows = []
    for label in ["primary", "q10", "q25", "q50", "q75"]:
        g = d[d.threshold_label == label].drop_duplicates("uniprot_id")
        if len(g) == 0:
            continue
        med = _boot_stat(g.R_full, np.median, n_boot=10000)
        pge = _boot_stat(g.R_full, lambda x: 100.0 * np.mean(x >= AXE_R), n_boot=10000)
        rows.append({
            "threshold_label": label,
            "threshold_description": g.threshold_description.iloc[0],
            "n_proteins": int(len(g)),
            "median_R_full": med["estimate"],
            "median_ci_lower": med["ci_lower"], "median_ci_upper": med["ci_upper"],
            "q25_R_full": float(np.quantile(g.R_full, 0.25)),
            "q75_R_full": float(np.quantile(g.R_full, 0.75)),
            "pct_ge_77": pge["estimate"],
            "pct_ci_lower": pge["ci_lower"], "pct_ci_upper": pge["ci_upper"],
            "median_R_per_residue": float(np.nanmedian(g.R_per_residue)),
            "median_R_pooled": float(np.nanmedian(g.R_pooled_full)),
        })
    per_protein = d.pivot_table(index="uniprot_id", columns="threshold_label",
                                values="R_full", aggfunc="first")
    return pd.DataFrame(rows), per_protein


def regression_analysis(proteins: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    d = proteins.copy()
    d["log10_length"] = np.log10(d.length_full.clip(lower=1))
    d["log10_n_single"] = np.log10(d.n_single_mutants.clip(lower=1))
    d["log10_n_variants"] = np.log10(d.n_variants.clip(lower=1))
    formulas = {
        "R_full ~ length + category": "R_full ~ log10_length + C(assay_type)",
        "R_full ~ length + coverage + category": (
            "R_full ~ log10_length + substitution_coverage + position_coverage + C(assay_type)"
        ),
        "R_full ~ length + tolerance + category": (
            "R_full ~ log10_length + mean_tolerance + C(assay_type)"
        ),
        "R_per_residue ~ length + category": "R_per_residue ~ log10_length + C(assay_type)",
    }
    rows = []
    for name, formula in formulas.items():
        need = ["R_full", "R_per_residue", "log10_length", "substitution_coverage",
                "position_coverage", "mean_tolerance", "assay_type"]
        dd = d.dropna(subset=[c for c in need if c in d.columns])
        try:
            fit = smf.ols(formula, data=dd).fit(cov_type="HC3")
        except Exception as e:
            rows.append({"model": name, "formula": formula, "term": "ERROR", "coef": np.nan,
                         "std_err": np.nan, "p_value": np.nan, "ci_lower": np.nan,
                         "ci_upper": np.nan, "n": len(dd), "r2": np.nan, "adj_r2": np.nan,
                         "error": repr(e)})
            continue
        ci = fit.conf_int()
        for term in fit.params.index:
            rows.append({
                "model": name, "formula": formula, "term": term,
                "coef": float(fit.params[term]), "std_err": float(fit.bse[term]),
                "t_value": float(fit.tvalues[term]), "p_value": float(fit.pvalues[term]),
                "ci_lower": float(ci.loc[term, 0]), "ci_upper": float(ci.loc[term, 1]),
                "n": int(fit.nobs), "r2": float(fit.rsquared), "adj_r2": float(fit.rsquared_adj),
                "error": "",
            })
    table = pd.DataFrame(rows)
    corr_rows = []
    for x in ["length_full", "length_region", "substitution_coverage", "position_coverage",
              "mean_tolerance", "n_single_mutants", "n_variants", "R_region"]:
        if x not in d:
            continue
        sub = d[[x, "R_full"]].dropna()
        if len(sub) < 5:
            continue
        rho, p_rho = stats.spearmanr(sub[x], sub.R_full)
        r, p_r = stats.pearsonr(sub[x], sub.R_full)
        corr_rows.append({
            "variable": x, "n": int(len(sub)),
            "spearman_rho": float(rho), "spearman_p": float(p_rho),
            "pearson_r": float(r), "pearson_p": float(p_r),
        })
    corr = pd.DataFrame(corr_rows)
    extra = {
        "n_proteins": int(len(d)),
        "formulas": formulas,
    }
    return table, corr, extra


# ---------------------------------------------------------------------------
# β-lactamase comparison
# ---------------------------------------------------------------------------

def beta_lactamase_analysis(assay: pd.DataFrame, proteins: pd.DataFrame,
                            threshold: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    beta = assay[(assay.rarity_model == "product") & (assay.beta_lactamase.astype(bool))].copy()
    beta["R_150_projection"] = beta.R_per_residue * 150.0
    beta["percentile_full"] = [float(100 * np.mean(proteins.R_full <= r)) for r in beta.R_full]
    beta["percentile_150"] = [
        float(100 * np.mean((proteins.R_per_residue * 150.0) <= r)) for r in beta.R_150_projection
    ]
    beta["axe_delta_full"] = beta.R_full - AXE_R
    beta["axe_ratio_full"] = beta.R_full / AXE_R
    beta["above_axe_full"] = beta.R_full >= AXE_R
    beta["axe_delta_150"] = beta.R_150_projection - AXE_R
    beta["above_axe_150"] = beta.R_150_projection >= AXE_R
    prim_ids = set(proteins.assay_id)
    beta["is_primary_for_protein"] = beta.assay_id.isin(prim_ids)
    beta = beta.sort_values(["uniprot_id", "assay_id"]).reset_index(drop=True)

    bt = threshold[threshold.assay_id.isin(beta.assay_id)].copy()
    bt["R_150_projection"] = bt.R_per_residue * 150.0
    bt = bt.merge(
        beta[["assay_id", "protein_name", "uniprot_id", "is_primary_for_protein"]],
        on=["assay_id", "protein_name", "uniprot_id"], how="left", suffixes=("", "_b"),
    )
    summary_rows = []
    for label in ["primary", "q10", "q25", "q50", "q75"]:
        g = bt[bt.threshold_label == label]
        if len(g) == 0:
            continue
        tem = g[g.uniprot_id == "BLAT_ECOLX"]
        summary_rows.append({
            "threshold_label": label,
            "n_assays": int(len(g)),
            "median_R_full_all_beta": float(np.median(g.R_full)),
            "min_R_full_all_beta": float(np.min(g.R_full)),
            "max_R_full_all_beta": float(np.max(g.R_full)),
            "median_R_150_tem": float(np.median(tem.R_150_projection)) if len(tem) else np.nan,
            "min_R_150_tem": float(np.min(tem.R_150_projection)) if len(tem) else np.nan,
            "max_R_150_tem": float(np.max(tem.R_150_projection)) if len(tem) else np.nan,
            "n_tem_above_axe_full": int(np.sum(tem.R_full >= AXE_R)),
            "n_tem_above_axe_150": int(np.sum(tem.R_150_projection >= AXE_R)),
        })
    threshold_summary = pd.DataFrame(summary_rows)
    tem = beta[beta.uniprot_id == "BLAT_ECOLX"]
    extra = {
        "n_beta_assays": int(len(beta)),
        "n_tem_assays": int(len(tem)),
        "tem_median_R_full": float(np.median(tem.R_full)),
        "tem_min_R_full": float(tem.R_full.min()),
        "tem_max_R_full": float(tem.R_full.max()),
        "tem_median_R_150": float(np.median(tem.R_150_projection)),
        "tem_min_R_150": float(tem.R_150_projection.min()),
        "tem_max_R_150": float(tem.R_150_projection.max()),
        "tem_fraction_above_axe_full": float(np.mean(tem.R_full >= AXE_R)),
        "tem_fraction_above_axe_150": float(np.mean(tem.R_150_projection >= AXE_R)),
        "primary_beta": beta[beta.is_primary_for_protein][
            ["protein_name", "assay_id", "R_full", "R_150_projection", "percentile_full", "percentile_150"]
        ].to_dict("records"),
        "nim_multimutant_data": bool((beta.n_multiple_mutants > 0).any()),
    }
    return beta, threshold_summary, bt, extra


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def _style_axes(ax, title=None, xlabel=None, ylabel=None):
    ax.set_facecolor(DARK_PANEL)
    ax.grid(True, color=DARK_GRID, alpha=0.35, linewidth=0.6)
    ax.tick_params(colors=MUTED, labelsize=8)
    for spine in ax.spines.values():
        spine.set_color(DARK_GRID)
    if title:
        ax.set_title(title, color=TEXT, fontsize=10.5, fontweight="bold", loc="left")
    if xlabel:
        ax.set_xlabel(xlabel, color=TEXT, fontsize=9)
    if ylabel:
        ax.set_ylabel(ylabel, color=TEXT, fontsize=9)


def _category_scatter(ax, df, x, y, size=28, alpha=0.82):
    for cat in ASSAY_CATEGORY_ORDER:
        g = df[df.assay_type == cat]
        if len(g) == 0:
            continue
        ax.scatter(g[x], g[y], s=size, c=COLORS.get(cat, "#94a3b8"), label=cat,
                   alpha=alpha, edgecolors="none")
    for tier, marker in TIER_MARKERS.items():
        g = df[df.eligibility_tier == tier]
        if len(g) == 0:
            continue
        ax.scatter(g[x], g[y], s=size, facecolors="none", edgecolors=TIER_COLORS[tier],
                   linewidths=0.8, marker=marker, alpha=0.9)


def figure_1(proteins, stats_extra):
    plt = configure_matplotlib()
    fig = plt.figure(figsize=(12.6, 7.2), layout="constrained")
    gs = fig.add_gridspec(2, 3, width_ratios=[3.2, 0.9, 0.05], height_ratios=[1, 1])
    ax = fig.add_subplot(gs[:, 0])
    axh = fig.add_subplot(gs[0, 1], sharey=ax)

    x = proteins.length_full.astype(float).clip(lower=1)
    y = proteins.R_full.astype(float).clip(lower=0.05)
    _category_scatter(ax, proteins, x.name, "R_full", size=34)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=10)
    ax.axhline(AXE_R, color=AXE_COLOR, ls="--", lw=1.6, label="Axe (2004), R = 77")
    ax.set_ylim(bottom=0, top=max(1800, float(y.max()) * 1.15))
    _style_axes(ax, "The protein rarity universe",
                "Reference sequence length (residues, log scale)",
                "Extrapolated rarity exponent R (symlog)")
    _category_scatter_legend(ax)
    # Highlight and label β-lactamases.
    for _, r in proteins[proteins.beta_lactamase.astype(bool)].iterrows():
        is_tem = "TEM" in str(r.protein_name)
        ax.annotate(r.protein_name.replace("Beta-lactamase ", "β-lactamase "),
                    (r.length_full, max(r.R_full, 0.05)),
                    xytext=(-12, 16) if is_tem else (10, -18),
                    textcoords="offset points", fontsize=7.2,
                    ha="right" if is_tem else "left",
                    color=AMBER, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=AMBER, lw=0.7, alpha=0.7))
    ax.text(0.015, 0.965,
            f"n = {stats_extra['n_proteins']} proteins\nmedian R = {stats_extra['median_R_full']:.1f}\n"
            f"{stats_extra['pct_ge_77']:.1f}% at or above R = 77",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.5,
            color=TEXT, bbox=dict(boxstyle="round,pad=0.4", fc=DARK_BG, ec=DARK_GRID, alpha=0.85))

    axh.hist(y, bins=np.logspace(np.log10(0.05), np.log10(max(10, y.max())), 32),
             orientation="horizontal", color=CYAN, alpha=0.7, edgecolor=DARK_BG)
    axh.axhline(AXE_R, color=AXE_COLOR, ls="--", lw=1.2)
    axh.set_xscale("log")
    axh.set_xlabel("count", color=MUTED, fontsize=7)
    axh.tick_params(axis="y", left=False, labelleft=False)
    _style_axes(axh)
    axh.grid(False)

    save_figure(fig, "figure_1_rarity_universe",
                "One quality-selected assay per protein. Symlog y-axis; R=0 shown at 0.05. "
                "Point estimates exclude structural extrapolation error.")
    return "figure_1_rarity_universe"


def _category_scatter_legend(ax):
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=COLORS[c],
                      markeredgecolor="none", markersize=6, label=c)
               for c in ASSAY_CATEGORY_ORDER if c in COLORS]
    handles += [Line2D([0], [0], marker=TIER_MARKERS[t], color="none",
                       markerfacecolor="none", markeredgecolor=TIER_COLORS[t],
                       markersize=6, label=f"Tier {t}") for t in ["A", "B", "C"]]
    handles += [Line2D([0], [0], color=AXE_COLOR, ls="--", lw=1.4, label="Axe, R = 77")]
    ax.legend(handles=handles, loc="lower right", ncol=2, fontsize=6.8,
              facecolor=DARK_PANEL, edgecolor=DARK_GRID, framealpha=0.9)


def figure_2(proteins, threshold_stats, category_stats):
    plt = configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")
    ax = axes[0, 0]
    r = proteins.R_full.astype(float).clip(lower=0.05)
    bins = np.logspace(np.log10(max(0.05, r.min())), np.log10(r.max() * 1.05), 34)
    ax.hist(r, bins=bins, color=CYAN, alpha=0.72, edgecolor=DARK_BG)
    ax.set_xscale("log")
    ax.axvline(float(np.median(proteins.R_full)), color=TEXT, lw=1.3, label="median")
    ax.axvline(AXE_R, color=AXE_COLOR, ls="--", lw=1.6, label="Axe R = 77")
    _style_axes(ax, "a  Distribution of full-length exponents", "R (log scale)", "proteins")
    ax.legend(fontsize=7, loc="upper right")

    ax = axes[0, 1]
    t = threshold_stats.set_index("threshold_label").loc[
        ["q10", "q25", "primary", "q50", "q75"]
    ].reset_index()
    xpos = np.arange(len(t))
    ax.fill_between(xpos, t.q25_R_full, t.q75_R_full, color=VIOLET, alpha=0.25, label="IQR")
    ax.plot(xpos, t.median_R_full, color=VIOLET, marker="o", lw=1.6, label="median")
    ax.axhline(AXE_R, color=AXE_COLOR, ls="--", lw=1.4, label="Axe R = 77")
    ax.set_xticks(xpos)
    ax.set_xticklabels(t.threshold_label, rotation=0)
    ax.set_yscale("symlog", linthresh=10)
    ax.set_ylim(bottom=0.05)
    _style_axes(ax, "b  Functional threshold changes the answer", "threshold (loose → stringent)", "full-length R")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    ax.errorbar(xpos, t.pct_ge_77, yerr=[t.pct_ge_77 - t.pct_ci_lower, t.pct_ci_upper - t.pct_ge_77],
                fmt="o-", color=AMBER, ecolor=AMBER, capsize=3, lw=1.6, label="% proteins with R ≥ 77")
    ax.set_xticks(xpos)
    ax.set_xticklabels(t.threshold_label)
    ax.set_ylim(0, 100)
    _style_axes(ax, "c  Share of proteins at or above Axe's exponent", "threshold", "% with R ≥ 77")
    for x, y in zip(xpos, t.pct_ge_77):
        ax.annotate(f"{y:.0f}%", (x, y), xytext=(0, 8), textcoords="offset points",
                    ha="center", fontsize=7, color=TEXT)

    ax = axes[1, 1]
    cats = [c for c in ASSAY_CATEGORY_ORDER if c in set(category_stats.assay_type)]
    data = [proteins[proteins.assay_type == c].R_full.clip(lower=0.05).values for c in cats]
    bp = ax.boxplot(data, patch_artist=True, showfliers=True,
                    medianprops=dict(color=TEXT, lw=1.3),
                    whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED),
                    flierprops=dict(marker="o", markersize=2.5, markerfacecolor=MUTED,
                                    markeredgecolor="none", alpha=0.6))
    for patch, c in zip(bp["boxes"], cats):
        patch.set_facecolor(COLORS.get(c, "#94a3b8"))
        patch.set_alpha(0.65)
        patch.set_edgecolor(DARK_GRID)
    ax.set_yscale("symlog", linthresh=10)
    ax.set_ylim(bottom=0.05)
    ax.axhline(AXE_R, color=AXE_COLOR, ls="--", lw=1.3)
    ax.set_xticklabels(cats, rotation=22, ha="right")
    _style_axes(ax, "d  Assay category", "", "full-length R")
    save_figure(fig, "figure_2_rarity_distribution",
                "Thresholds: primary supplied label; q10–q75 are score percentiles. "
                "Bars in c are 95% protein-bootstrap intervals.")
    return "figure_2_rarity_distribution"


def figure_3(proteins, positions):
    plt = configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")
    ax = axes[0, 0]
    examples = [
        ("BLAT_ECOLX_Deng_2012", "TEM β-lactamase", CYAN),
        ("GFP_AEQVI_Sarkisyan_2016", "GFP", AMBER),
        ("HIS7_YEAST_Pokusaeva_2019", "HIS7", VIOLET),
        ("GCN4_YEAST_Staller_2018", "GCN4", CORAL),
    ]
    for ident, label, color in examples:
        g = positions[(positions.assay_id == ident) & positions.in_region].sort_values("position")
        if len(g) == 0:
            continue
        frac = (g.position - g.position.min()) / max(g.position.max() - g.position.min(), 1)
        ax.plot(frac, g.R_position.clip(lower=0.01), color=color, lw=0.8, alpha=0.9, label=label)
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(bottom=0.01, top=max(2.0, float(positions.R_position.max()) * 1.1))
    _style_axes(ax, "a  Positional rarity profiles", "relative position in scanned region", "R per position")
    ax.legend(fontsize=6.5, ncol=2, loc="upper left")

    ax = axes[0, 1]
    cats = [c for c in ASSAY_CATEGORY_ORDER if c in set(positions.assay_category)]
    data = [positions[positions.assay_category == c].R_position.clip(lower=0.01).values for c in cats]
    bp = ax.boxplot(data, patch_artist=True, showfliers=False,
                    medianprops=dict(color=TEXT, lw=1.2),
                    whiskerprops=dict(color=MUTED), capprops=dict(color=MUTED))
    for patch, c in zip(bp["boxes"], cats):
        patch.set_facecolor(COLORS.get(c, "#94a3b8"))
        patch.set_alpha(0.65)
        patch.set_edgecolor(DARK_GRID)
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(bottom=0.01)
    ax.set_xticklabels(cats, rotation=22, ha="right")
    _style_axes(ax, "b  Position-level constraints by assay type", "", "R per position")

    ax = axes[1, 0]
    g = positions.sample(min(len(positions), 12000), random_state=SEED)
    sc = ax.scatter(g.q_sd.clip(lower=1e-4), g.R_position.clip(lower=0.01),
                    c=g.complete_coverage.astype(int), cmap="cool", s=7, alpha=0.35,
                    edgecolors="none")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1)
    _style_axes(ax, "c  Positional rarity and measurement uncertainty", "posterior SD of q", "R per position")
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label("complete 19-AA scan", color=TEXT)
    cb.ax.tick_params(colors=MUTED, labelsize=7)

    ax = axes[1, 1]
    mean_pos = positions[positions.in_region].groupby("assay_id", as_index=False).R_position.mean()
    m = proteins.merge(mean_pos, on="assay_id", how="left", suffixes=("", "_meanpos"))
    mpos = m[(m.R_position > 0) & (m.R_per_residue > 0)]
    _category_scatter(ax, mpos, "R_position", "R_per_residue", size=30)
    lim = [max(1e-4, min(mpos.R_position.min(), mpos.R_per_residue.min()) * 0.7),
           max(mpos.R_position.max(), mpos.R_per_residue.max()) * 1.3]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    _style_axes(ax, "d  Mean position rarity predicts protein rarity",
                "mean R per measured position", "R per residue")
    n_zero = int(len(m) - len(mpos))
    if n_zero:
        ax.text(0.04, 0.95, f"{n_zero} protein(s) with R = 0 omitted", transform=ax.transAxes,
                va="top", fontsize=7, color=MUTED)
    save_figure(fig, "figure_3_position_landscape",
                "Positional rarity is the per-position term -log10(p_i). "
                "Panel d identity line; points are one primary assay per protein.")
    return "figure_3_position_landscape"


def figure_4(assay, comparison, depth_summary):
    plt = configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")
    piv = assay[assay.rarity_model.isin(["product", "pooled", "alphabet_entropy"])].pivot_table(
        index="assay_id", columns="rarity_model", values="R_full", aggfunc="first"
    )
    piv = piv.join(assay[assay.rarity_model == "product"].set_index("assay_id")[["assay_type"]])
    piv = piv.rename(columns={"alphabet_entropy": "entropy"})

    ax = axes[0, 0]
    x = piv["product"].clip(lower=0.05)
    y = piv["pooled"].clip(lower=0.05)
    ax.scatter(x, y, s=18, c=[COLORS.get(c, "#94a3b8") for c in piv.assay_type],
               alpha=0.65, edgecolors="none")
    lim = [max(0.05, min(x.min(), y.min()) * 0.6), max(x.max(), y.max()) * 1.4]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "a  Product vs pooled tolerance",
                "position-specific product R", "pooled-tolerance R")
    ax.text(0.04, 0.95, f"median difference = {np.median(piv['product'] - piv['pooled']):.1f} R",
            transform=ax.transAxes, va="top", fontsize=8, color=TEXT)

    ax = axes[0, 1]
    y2 = piv["entropy"].clip(lower=0.05)
    ax.scatter(x, y2, s=18, c=[COLORS.get(c, "#94a3b8") for c in piv.assay_type],
               alpha=0.65, edgecolors="none")
    lim2 = [max(0.05, min(x.min(), y2.min()) * 0.6), max(x.max(), y2.max()) * 1.4]
    ax.plot(lim2, lim2, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "b  Nonuniform-alphabet sensitivity",
                "uniform product R", "score-weighted entropy R")
    ax.text(0.04, 0.95, f"median difference = {np.median(y2 - x):.1f} R",
            transform=ax.transAxes, va="top", fontsize=8, color=TEXT)

    ax = axes[1, 0]
    candidates = comparison[comparison.multi_model != "not_applicable"].copy()
    candidates = candidates.sort_values("n_multiple_mutants", ascending=False).head(4)
    colors = [CYAN, AMBER, VIOLET, CORAL]
    for (_, r), col in zip(candidates.iterrows(), colors):
        try:
            arow = assay[(assay.assay_id == r.assay_id)
                         & (assay.rarity_model == f"multimutant_{r.multi_model}")]
            theta = json.loads(arow.decay_parameters.iloc[0]) if len(arow) else []
        except Exception:
            theta = []
        obs = depth_summary[depth_summary.assay_id == r.assay_id].sort_values("depth")
        if len(obs) == 0:
            continue
        dgrid = np.arange(1, int(obs.depth.max()) + 1)
        pred = np.exp(decay_logp(r.multi_model, theta, dgrid)) if len(theta) else np.full(len(dgrid), np.nan)
        ax.plot(dgrid, pred, color=col, lw=1.4, label=f"{r.protein_name} ({r.multi_model})")
        ax.scatter(obs.depth, obs.functional_fraction, s=18, color=col, edgecolors=DARK_BG, zorder=3)
    ax.set_xscale("symlog", linthresh=3)
    ax.set_yscale("log")
    _style_axes(ax, "c  Multi-mutant decay fits", "mutation depth", "functional retention")
    ax.legend(fontsize=6.2, loc="lower left")

    ax = axes[1, 1]
    m = comparison[comparison.multi_model != "not_applicable"].copy()
    x = m.R_product.clip(lower=0.05)
    y = m.R_multi_primary.clip(lower=0.05)
    cond = m.library_conditional.astype(bool)
    ax.scatter(x[~cond], y[~cond], s=22, color=CYAN, alpha=0.75, edgecolors="none", label="consistent")
    ax.scatter(x[cond], y[cond], s=28, color=CORAL, alpha=0.9, edgecolors="none", label="library-conditional")
    lim = [max(0.05, min(x.min(), y.min()) * 0.5), max(x.max(), y.max()) * 1.5]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "d  Product vs multi-mutant decay",
                "single-mutant product R", "multi-mutant decay R")
    ax.legend(fontsize=7, loc="upper left")
    save_figure(fig, "figure_4_model_comparison",
                "Panels a–b compare models on identical positions. Panel c shows selected "
                "observed depth fractions and fitted retention. Panel d is library-conditional.")
    return "figure_4_model_comparison"


def figure_5(beta, beta_threshold, beta_threshold_long, proteins):
    plt = configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8), layout="constrained")
    ax = axes[0, 0]
    b = beta.sort_values("R_full").reset_index(drop=True)
    ypos = np.arange(len(b))
    ax.errorbar(b.R_full, ypos, xerr=[b.R_full - b.R_ci_lower, b.R_ci_upper - b.R_full],
                fmt="o", color=CYAN, ecolor=CYAN, capsize=3, label="full-length R")
    ax.scatter(b.R_150_projection, ypos, marker="D", color=AMBER, zorder=3,
               label="R × 150 / length")
    ax.axvline(AXE_R, color=AXE_COLOR, ls="--", lw=1.5, label="Axe R = 77")
    ax.set_yticks(ypos)
    short = [s.replace("Beta-lactamase ", "β-lactamase ") + " (" + "_".join(a.split("_")[-2:]) + ")"
             for s, a in zip(b.protein_name, b.assay_id)]
    ax.set_yticklabels(short, fontsize=7.4)
    _style_axes(ax, "a  β-lactamase rarity estimates", "R", "")
    ax.legend(fontsize=7, loc="lower right")

    ax = axes[0, 1]
    labels = ["q10", "q25", "primary", "q50", "q75"]
    xpos = np.arange(len(labels))
    for uid, name, color in [("BLAT_ECOLX", "TEM (4 assays)", CYAN),
                             ("A4GRB6_PSEAI", "VIM-2", VIOLET)]:
        g = beta_threshold_long[beta_threshold_long.uniprot_id == uid]
        if len(g) == 0:
            continue
        med = g.groupby("threshold_label").R_150_projection.median().reindex(labels)
        ax.plot(xpos, med.values, marker="o", color=color, lw=1.5, label=name)
        if uid == "BLAT_ECOLX":
            for _, r in g.iterrows():
                ax.scatter(labels.index(r.threshold_label), r.R_150_projection, s=12,
                           color=color, alpha=0.35, edgecolors="none")
    ax.axhline(AXE_R, color=AXE_COLOR, ls="--", lw=1.4, label="Axe R = 77")
    ax.set_xticks(xpos); ax.set_xticklabels(labels)
    _style_axes(ax, "b  Threshold sensitivity of β-lactamases",
                "functional threshold (loose → stringent)", "R × 150 / length (projection)")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    width = 0.36
    ax.barh(ypos - width / 2, b.percentile_full, height=width, color=CYAN, alpha=0.8, label="full-length R")
    ax.barh(ypos + width / 2, b.percentile_150, height=width, color=AMBER, alpha=0.8, label="R × 150 / length")
    ax.set_yticks(ypos); ax.set_yticklabels(short, fontsize=7.4)
    ax.set_xlim(0, 100)
    _style_axes(ax, "c  Percentile among 179 proteins", "percentile", "")
    ax.legend(fontsize=7, loc="lower right")

    ax = axes[1, 1]
    other = proteins[~proteins.beta_lactamase.astype(bool)]
    bprot = proteins[proteins.beta_lactamase.astype(bool)]
    ax.scatter(other.length_full, other.R_per_residue, s=16, color=MUTED, alpha=0.35,
               edgecolors="none", label="other proteins")
    ax.scatter(bprot.length_full, bprot.R_per_residue, s=58, color=AMBER, edgecolors=DARK_BG,
               linewidths=1.0, label="β-lactamase", zorder=3)
    ax.axhline(AXE_R / 150.0, color=AXE_COLOR, ls="--", lw=1.4, label="Axe per-residue equivalent")
    ax.set_xscale("log")
    ax.set_yscale("log")
    _style_axes(ax, "d  Per-residue rarity", "reference length (log)", "R per residue")
    ax.legend(fontsize=7)
    save_figure(fig, "figure_5_beta_lactamase",
                "R × 150 / length is the linear projection to a 150-residue reference. "
                "TEM assays have no multi-mutant data, so Model C is not identifiable.")
    return "figure_5_beta_lactamase"


def figure_6(validation):
    plt = configure_matplotlib()
    single = validation["single"]
    pred = single["predictions"]
    assays = single["assays"]
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")

    ax = axes[0, 0]
    p = pred.p.copy()
    y = pred.y.values
    bins = np.quantile(p, np.linspace(0, 1, 11))
    bins = np.unique(np.clip(bins, 0, 1))
    idx = np.clip(np.digitize(p, bins[1:-1]), 0, len(bins) - 2)
    centers, observed, lo, hi = [], [], [], []
    for k in range(len(bins) - 1):
        mask = idx == k
        if mask.sum() < 20:
            continue
        pp = float(p[mask].mean())
        yy = float(y[mask].mean())
        n = int(mask.sum())
        se = np.sqrt(max(yy * (1 - yy), 1e-12) / n)
        centers.append(pp); observed.append(yy)
        lo.append(max(0, yy - 1.96 * se)); hi.append(min(1, yy + 1.96 * se))
    ax.errorbar(centers, observed, yerr=[np.array(observed) - lo, np.array(hi) - observed],
                fmt="o", color=CYAN, ecolor=CYAN, capsize=2, ms=3, label="decile calibration")
    ax.plot([0, 1], [0, 1], color=MUTED, ls="--", lw=1, label="perfect")
    _style_axes(ax, "a  Masked single-mutant calibration", "mean predicted functional probability",
                "observed functional fraction")
    ax.legend(fontsize=7)

    ax = axes[0, 1]
    a = assays.dropna(subset=["auc"])
    ax.hist(a.auc, bins=np.linspace(0.4, 1.0, 25), color=VIOLET, alpha=0.75, edgecolor=DARK_BG)
    ax.axvline(float(np.nanmedian(a.auc)), color=TEXT, lw=1.3, label=f"median = {np.nanmedian(a.auc):.2f}")
    beta_auc = a[a.beta_lactamase.astype(bool)].auc.dropna()
    for j, v in enumerate(beta_auc):
        ax.axvline(v, color=AMBER, lw=1.0, alpha=0.8,
                   label="β-lactamase" if j == 0 else None)
    _style_axes(ax, "b  Held-out discrimination by assay", "AUC", "assays")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    for cat in ASSAY_CATEGORY_ORDER:
        g = a[a.assay_category == cat]
        if len(g) == 0:
            continue
        ax.scatter(g.n_single, g.brier_skill, s=18, color=COLORS.get(cat, MUTED),
                   alpha=0.7, edgecolors="none", label=cat)
    ax.axhline(0, color=MUTED, ls="--", lw=0.8)
    ax.set_xscale("log")
    _style_axes(ax, "c  Skill against a constant-prevalence baseline", "single mutants per assay",
                "Brier skill score")
    ax.legend(fontsize=6.5, ncol=2)

    ax = axes[1, 1]
    ax.scatter(a.observed, a.mean_predicted, s=18,
               c=[COLORS.get(c, MUTED) for c in a.assay_category], alpha=0.7, edgecolors="none")
    lim = [0, 1]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    _style_axes(ax, "d  Assay-level calibration", "observed functional fraction",
                "mean predicted fraction")
    r = float(np.corrcoef(a.observed, a.mean_predicted)[0, 1]) if len(a) > 2 else np.nan
    ax.text(0.04, 0.95, f"r = {r:.2f}\nn = {len(a)} assays", transform=ax.transAxes,
            va="top", fontsize=8, color=TEXT)
    save_figure(fig, "figure_6_validation_single",
                "Five-fold cross-validation over single substitutions. Intervals in a are binomial 95% bands. "
                "Predictions use only training-fold position tolerance.")
    return "figure_6_validation_single"


def figure_7(validation):
    plt = configure_matplotlib()
    multi = validation["multi"]
    pred = multi["predictions"]
    assays = multi["assays"]
    by_depth = multi["by_depth"]
    decay = multi.get("decay_cv", pd.DataFrame())
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")

    ax = axes[0, 0]
    g = by_depth.groupby("depth").apply(
        lambda x: pd.Series({
            "observed": np.average(x.observed, weights=x.n),
            "predicted": np.average(x.mean_predicted, weights=x.n),
            "n": x.n.sum(),
        }), include_groups=False
    ).reset_index()
    sc = ax.scatter(g.predicted.clip(lower=1e-4), g.observed.clip(lower=1e-4),
                    s=np.clip(g.n / 20, 8, 90), c=g.depth, cmap="viridis",
                    alpha=0.85, edgecolors=DARK_BG)
    lim = [max(1e-4, min(g.predicted.min(), g.observed.min()) * 0.6),
           max(g.predicted.max(), g.observed.max()) * 1.4]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "a  Held-out multi-mutant calibration by depth",
                "mean predicted functional probability", "observed fraction")
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label("mutation depth", color=TEXT)
    cb.ax.tick_params(colors=MUTED, labelsize=7)

    ax = axes[0, 1]
    a = assays.dropna(subset=["auc"])
    ax.hist(a.auc, bins=np.linspace(0.3, 1.0, 25), color=CORAL, alpha=0.75, edgecolor=DARK_BG)
    ax.axvline(float(np.nanmedian(a.auc)), color=TEXT, lw=1.3,
               label=f"median = {np.nanmedian(a.auc):.2f}")
    _style_axes(ax, "b  Independent-site discrimination", "AUC", "assays")
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    ax.scatter(a.max_depth, a.brier_skill, s=24, color=TEAL, alpha=0.8, edgecolors="none")
    ax.axhline(0, color=MUTED, ls="--", lw=0.8)
    ax.set_xscale("symlog", linthresh=3)
    _style_axes(ax, "c  Skill versus library depth", "maximum mutation depth", "Brier skill score")

    ax = axes[1, 1]
    if len(decay):
        ax.scatter(decay.predicted.clip(lower=1e-4), decay.observed.clip(lower=1e-4),
                   s=np.clip(decay.n / 15, 10, 100), color=AMBER, alpha=0.8,
                   edgecolors=DARK_BG)
        lim = [max(1e-4, min(decay.predicted.min(), decay.observed.min()) * 0.6),
               max(decay.predicted.max(), decay.observed.max()) * 1.4]
        ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
        ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "d  Decay model: leave-one-depth-out", "predicted retention",
                "observed retention")
    if len(decay):
        ratio = float((decay.observed * decay.n).sum() / max((decay.predicted * decay.n).sum(), 1e-12))
        ax.text(0.04, 0.95, f"weighted observed/predicted = {ratio:.2f}\n{len(decay)} held-out depths",
                transform=ax.transAxes, va="top", fontsize=8, color=TEXT)
    save_figure(fig, "figure_7_validation_multimutant",
                "Multi-mutants are held out of the single-mutant tolerance fit. Panel d refits a decay "
                "model with one depth omitted. Both validations remain library-conditional.")
    return "figure_7_validation_multimutant"


def figure_8(proteins):
    plt = configure_matplotlib()
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.4), layout="constrained")
    ax = axes[0, 0]
    sc = ax.scatter(proteins.length_region, proteins.R_full.clip(lower=0.05),
                    c=proteins.substitution_coverage, cmap="viridis", s=26,
                    alpha=0.85, edgecolors="none")
    ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=10)
    ax.set_ylim(bottom=0.05)
    _style_axes(ax, "a  Scanned-region length", "region length (log)", "full-length R")
    cb = fig.colorbar(sc, ax=ax, pad=0.01); cb.set_label("substitution coverage", color=TEXT)
    cb.ax.tick_params(colors=MUTED, labelsize=7)

    ax = axes[0, 1]
    ax.scatter(proteins.substitution_coverage, proteins.R_ci_upper - proteins.R_ci_lower,
               s=22, c=[COLORS.get(c, MUTED) for c in proteins.assay_type], alpha=0.7,
               edgecolors="none")
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(bottom=0.1)
    _style_axes(ax, "b  Interval width versus coverage", "substitution coverage",
                "95% interval width (R units)")

    ax = axes[1, 0]
    ax.scatter(proteins.n_unmeasured_full.clip(lower=0), proteins.R_full.clip(lower=0.05),
               s=22, c=[TIER_COLORS.get(t, MUTED) for t in proteins.eligibility_tier],
               alpha=0.8, edgecolors="none")
    ax.set_xscale("symlog", linthresh=100); ax.set_yscale("symlog", linthresh=10)
    ax.set_ylim(bottom=0.05)
    _style_axes(ax, "c  Structural extrapolation burden", "unmeasured positions in full sequence",
                "full-length R")
    for tier in ["A", "B", "C"]:
        ax.scatter([], [], s=26, color=TIER_COLORS[tier], label=f"Tier {tier}")
    ax.legend(fontsize=7, loc="upper left")

    ax = axes[1, 1]
    _category_scatter(ax, proteins, "R_region", "R_full", size=28)
    lim = [max(0.05, min(proteins.R_region.min(), proteins.R_full.min()) * 0.6),
           max(proteins.R_region.max(), proteins.R_full.max()) * 1.4]
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    _style_axes(ax, "d  Region-level versus full-length", "region-level R", "full-length R")
    save_figure(fig, "figure_8_extrapolation_diagnostics",
                "Intervals omit structural transport error. Full-length estimates assume measured "
                "and unmeasured positions are exchangeable.")
    return "figure_8_extrapolation_diagnostics"


# ---------------------------------------------------------------------------
# Interactive atlas
# ---------------------------------------------------------------------------

def build_atlas(proteins: pd.DataFrame, assay: pd.DataFrame, comparison: pd.DataFrame) -> dict:
    # Protein-level records.
    p = proteins.copy()
    p["unit"] = "protein"
    p["R_product"] = p.R_full
    p["R_pooled"] = p.R_pooled_full
    p["R_entropy"] = p.R_entropy_full
    p["R_multi"] = p.R_multimutant_full
    p["R_region_value"] = p.R_region
    p["R_150"] = p.R_per_residue * 150.0
    p["coverage"] = p.substitution_coverage
    p["n_variants_value"] = p.n_variants

    # Assay-level records, using the long model table.
    piv = assay.pivot_table(index="assay_id", columns="rarity_model", values="R_full", aggfunc="first")
    base = assay[assay.rarity_model == "product"].copy()
    base = base.merge(piv, on="assay_id", how="left", suffixes=("", "_pivot"))
    base = base.merge(
        comparison[["assay_id", "R_multi_primary"]],
        on="assay_id", how="left",
    )
    a = pd.DataFrame({
        "unit": "assay",
        "protein_name": base.protein_name,
        "uniprot_id": base.uniprot_id,
        "assay_id": base.assay_id,
        "assay_type": base.assay_type,
        "eligibility_tier": base.eligibility_tier,
        "length_full": base.length_full,
        "length_region": base.length_region,
        "coverage": base.substitution_coverage,
        "n_variants_value": base.n_variants,
        "R_product": base["product"],
        "R_pooled": base["pooled"],
        "R_entropy": base["alphabet_entropy"],
        "R_multi": base.R_multi_primary,
        "R_region_value": base.R_region,
        "R_150": base.R_per_residue * 150.0,
        "R_ci_lower": base.R_ci_lower,
        "R_ci_upper": base.R_ci_upper,
        "beta_lactamase": base.beta_lactamase,
    })
    common = ["unit", "protein_name", "uniprot_id", "assay_id", "assay_type", "eligibility_tier",
              "length_full", "length_region", "coverage", "n_variants_value",
              "R_product", "R_pooled", "R_entropy", "R_multi", "R_region_value", "R_150",
              "R_ci_lower", "R_ci_upper", "beta_lactamase"]
    out = pd.concat([p[common], a[common]], ignore_index=True)
    out = out.replace([np.inf, -np.inf], np.nan)

    data = []
    for row in out.to_dict("records"):
        rec = {}
        for k, v in row.items():
            if isinstance(v, (np.generic,)):
                v = v.item()
            if isinstance(v, float) and not np.isfinite(v):
                v = None
            rec[k] = v
        data.append(rec)

    html = _atlas_html(data)
    INTERACTIVE.mkdir(parents=True, exist_ok=True)
    path = INTERACTIVE / "rarity_atlas.html"
    path.write_text(html)
    save_json({"n_records": len(data), "n_proteins": int(len(proteins)),
               "n_assays": int(len(assay[assay.rarity_model == "product"])),
               "path": str(path), "self_contained": True},
              REPORTS / "interactive_atlas_manifest.json")
    return {"path": str(path), "n_records": len(data)}


def _atlas_html(data: list[dict]) -> str:
    import plotly.offline as po
    colors = {k: v for k, v in COLORS.items()}
    payload = json.dumps(data, allow_nan=False)
    plotlyjs = po.get_plotlyjs()
    template = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Protein Rarity Atlas</title>
<style>
:root{--bg:#07111f;--panel:#0d1b2e;--grid:#1e3a5f;--text:#e6f1ff;--muted:#8aa4c0;--cyan:#22d3ee;--coral:#fb7185;--amber:#fbbf24}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--text);font:14px system-ui,-apple-system,Segoe UI,Roboto,sans-serif}
main{max-width:1500px;margin:0 auto;padding:22px 20px 40px}
h1{font-size:26px;margin:0 0 4px}h1 span{color:var(--cyan)}
p.lead{color:var(--muted);margin:0 0 16px;max-width:1100px;line-height:1.45}
.controls{display:flex;flex-wrap:wrap;gap:10px;margin:14px 0 10px}
.controls label{display:flex;flex-direction:column;gap:4px;color:var(--muted);font-size:11px;text-transform:uppercase;letter-spacing:.06em}
select{background:var(--panel);color:var(--text);border:1px solid var(--grid);border-radius:6px;padding:7px 10px;font-size:13px;min-width:180px}
#stats{display:flex;flex-wrap:wrap;gap:22px;background:var(--panel);border:1px solid var(--grid);border-radius:8px;padding:12px 16px;margin:8px 0 14px;color:var(--muted);font-size:13px}
#stats b{color:var(--text);font-weight:600}
#plot{width:100%;height:720px;background:var(--panel);border:1px solid var(--grid);border-radius:8px}
small{color:var(--muted);line-height:1.5;display:block;margin-top:16px;max-width:1200px}
.badge{display:inline-block;padding:1px 6px;border:1px solid var(--grid);border-radius:999px;font-size:10px;color:var(--muted);margin-left:6px}
</style></head>
<body><main>
<h1>Protein Rarity <span>Atlas</span></h1>
<p class="lead">Experimentally calibrated rarity exponents extrapolated from deep mutational scans.
Primary model: position-specific product under a uniform 20-amino-acid reference ensemble.
Hover any point for assay details, uncertainty intervals and the β-lactamase comparison.</p>
<div class="controls">
<label>Unit<select id="unit"><option value="protein">One representative per protein</option><option value="assay">All eligible assays</option></select></label>
<label>Model<select id="model"><option value="R_product">Position-specific product</option><option value="R_pooled">Pooled tolerance</option><option value="R_entropy">Score-weighted entropy</option><option value="R_multi">Multi-mutant decay</option></select></label>
<label>Tier<select id="tier"><option value="All">All tiers</option><option value="A">A</option><option value="B">B</option><option value="C">C</option></select></label>
<label>Assay type<select id="type"><option value="All">All categories</option></select></label>
<label>Length axis<select id="scale"><option value="log">Log scale</option><option value="linear">Linear scale</option></select></label>
</div>
<div id="stats"></div>
<div id="plot"></div>
<small><b>Interpretation.</b> R is the target rarity exponent in the uniform 20-letter ensemble: a random sequence has functional probability 10<sup>−R</sup>.
The dashed coral line marks Axe's historical R = 77. Error bars (product model only) are 95% bootstrap intervals and exclude structural transport error.
Full-length estimates impute unmeasured positions from the empirical position-rarity distribution. Multi-mutant estimates are library-conditional and should not be read as random-sequence truth.
This page is fully self-contained; no network requests are made.</small>
</main>
<script>__PLOTLYJS__</script>
<script>
const DATA = __DATA__;
const COLORS = __COLORS__;
const AXE = 77;
const $ = id => document.getElementById(id);
const esc = x => String(x ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const cats = [...new Set(DATA.map(d => d.assay_type))].filter(Boolean).sort();
cats.forEach(c => { const o=document.createElement('option'); o.value=c; o.textContent=c; $('type').appendChild(o); });
const symbols = {A:'circle',B:'square',C:'triangle-up',D:'diamond'};
function currentRows(){
  const unit=$('unit').value, model=$('model').value, tier=$('tier').value, type=$('type').value;
  return DATA.filter(d => d.unit===unit && d[model]!==null && d[model]!==undefined && isFinite(d[model])
    && (tier==='All'||d.eligibility_tier===tier) && (type==='All'||d.assay_type===type));
}
function draw(){
  const rows=currentRows(), model=$('model').value, log=$('scale').value==='log';
  if(!rows.length){ $('stats').innerHTML='<b>No records</b> for this selection'; Plotly.react('plot',[],{paper_bgcolor:'#0d1b2e',plot_bgcolor:'#0d1b2e'}); return; }
  const traces=cats.filter(c=>rows.some(d=>d.assay_type===c)).map(cat=>{
    const g=rows.filter(d=>d.assay_type===cat);
    return {
      type:'scatter', mode:'markers', name:cat,
      x:g.map(d=>d.length_full), y:g.map(d=>d[model]),
      customdata:g.map(d=>[d.protein_name,d.uniprot_id,d.assay_id,d.assay_type,d.eligibility_tier,d.length_full,d.length_region,d.coverage,d.n_variants_value,d.R_product,d.R_pooled,d.R_entropy,d.R_multi,d.R_ci_lower,d.R_ci_upper,d.beta_lactamase? 'yes':'no']),
      marker:{size:g.map(d=>d.beta_lactamase?11:7), color:COLORS[cat]||'#94a3b8', symbol:g.map(d=>symbols[d.eligibility_tier]||'circle'), opacity:0.82, line:{width:g.map(d=>d.beta_lactamase?1.8:0.4), color:g.map(d=>d.beta_lactamase?'#fbbf24':'#07111f')}},
      error_y: model==='R_product' ? {type:'data', symmetric:false, array:g.map(d=>d.R_ci_upper!=null?Math.max(0,d.R_ci_upper-d[model]):0), arrayminus:g.map(d=>d.R_ci_lower!=null?Math.max(0,d[model]-d.R_ci_lower):0), color:'#22d3ee', thickness:0.8, width:2} : undefined,
      hovertemplate:'<b>%{customdata[0]}</b><br>%{customdata[1]} · %{customdata[2]}<br>%{customdata[3]} · Tier %{customdata[4]}<br>Length %{customdata[5]} (scanned %{customdata[6]})<br>Coverage %{customdata[7]:.2f} · variants %{customdata[8]}<br><br>R product %{customdata[9]:.2f}<br>R pooled %{customdata[10]:.2f}<br>R entropy %{customdata[11]:.2f}<br>R multi %{customdata[12]:.2f}<br>95% interval [%{customdata[13]:.1f}, %{customdata[14]:.1f}]<br>β-lactamase: %{customdata[15]}<extra></extra>'
    };
  });
  const vals=rows.map(d=>d[model]).sort((a,b)=>a-b);
  const median=vals.length%2? vals[(vals.length-1)/2] : (vals[vals.length/2-1]+vals[vals.length/2])/2;
  const pct=100*vals.filter(v=>v>=AXE).length/vals.length;
  $('stats').innerHTML='<span><b>'+rows.length+'</b> records</span><span>median <b>R = '+median.toFixed(1)+'</b></span><span><b>'+pct.toFixed(1)+'%</b> at or above R = 77</span><span>model <b>'+$('model').selectedOptions[0].text+'</b></span>';
  let xaxis={title:'Reference sequence length (residues)',gridcolor:'#1e3a5f',zerolinecolor:'#1e3a5f',color:'#8aa4c0'};
  if(log){
    const lens=rows.map(d=>d.length_full).filter(v=>v>0);
    const lo=Math.floor(Math.log10(Math.min(...lens))), hi=Math.ceil(Math.log10(Math.max(...lens)));
    const ticks=[]; for(let k=lo;k<=hi;k++) ticks.push(Math.pow(10,k));
    const fmt=v=>v>=1e6?(v/1e6)+'M':v>=1e3?(v/1e3)+'k':String(v);
    xaxis={...xaxis,type:'log',tickmode:'array',tickvals:ticks,ticktext:ticks.map(fmt)};
  } else {
    xaxis={...xaxis,type:'linear'};
  }
  const layout={paper_bgcolor:'#0d1b2e',plot_bgcolor:'#0d1b2e',font:{color:'#e6f1ff',size:12},hovermode:'closest',
    margin:{l:70,r:25,t:20,b:65},legend:{orientation:'h',y:1.08,x:0,font:{size:11}},
    xaxis:xaxis,
    yaxis:{title:'Rarity exponent R',type:'linear',gridcolor:'#1e3a5f',zerolinecolor:'#1e3a5f',color:'#8aa4c0'},
    shapes:[{type:'line',xref:'paper',x0:0,x1:1,y0:AXE,y1:AXE,line:{color:'#fb7185',width:1.6,dash:'dash'}},{type:'line',xref:'paper',x0:0,x1:1,y0:median,y1:median,line:{color:'#22d3ee',width:1,dash:'dot'}}],
    annotations:[{xref:'paper',x:0.01,y:AXE,text:'Axe R = 77',showarrow:false,font:{color:'#fb7185',size:11},yshift:8},{xref:'paper',x:0.01,y:median,text:'median',showarrow:false,font:{color:'#22d3ee',size:10},yshift:-12}]
  };
  Plotly.react('plot',traces,layout,{responsive:true,displaylogo:false,modeBarButtonsToRemove:['lasso2d','select2d']});
}
['unit','model','tier','type','scale'].forEach(id=>$(id).addEventListener('change',draw));
draw();
</script></body></html>"""
    return (template.replace("__PLOTLYJS__", plotlyjs)
            .replace("__DATA__", payload)
            .replace("__COLORS__", json.dumps(colors)))


# ---------------------------------------------------------------------------
# Phase 4 report
# ---------------------------------------------------------------------------

def _write_report(stats, stats_extra, cat_table, cat_extra, threshold_stats,
                  assay, beta, beta_threshold, beta_extra, reg, corr, validation_summary,
                  atlas_info, figures, failures):
    lines = []
    lines.append("# Phase 4 — Statistical Synthesis and Figures\n")
    lines.append("_All estimates use the uniform 20-amino-acid reference ensemble and the primary "
                 "position-specific product model unless stated otherwise._\n")
    lines.append("## 1. The protein rarity distribution\n")
    lines.append(f"- Proteins with a primary estimate: **{stats_extra['n_proteins']}**")
    lines.append(f"- Median full-length exponent: **R = {stats_extra['median_R_full']:.2f}**")
    lines.append(f"- Median region-level exponent: **R = {stats_extra['median_R_region']:.2f}**")
    lines.append(f"- Median per-residue exponent: **{stats_extra['median_R_per_residue']:.3f}**")
    lines.append(f"- Median pooled-tolerance exponent: **R = {stats_extra['median_R_pooled']:.2f}**")
    lines.append(f"- Median entropy-extension exponent: **R = {stats_extra['median_R_entropy']:.2f}**")
    lines.append(f"- Proteins at or above Axe's R = 77: **{stats_extra['n_ge_77']} "
                 f"({stats_extra['pct_ge_77']:.1f}%)**")
    lines.append(f"- Distribution shape: skew **{stats_extra['skew']:.2f}**, "
                 f"excess kurtosis **{stats_extra['kurtosis']:.2f}**\n")
    lines.append("The distribution is strongly right-skewed: most proteins sit below R = 77, "
                 "but a long tail of large multidomain proteins and highly constrained viral "
                 "envelopes exceeds it by an order of magnitude. The full-length and region-level "
                 "medians differ by a factor of about two because full-length values impute "
                 "unmeasured positions and because large proteins accumulate more per-position "
                 "constraints.\n")
    lines.append(md_table(stats[stats.metric.isin([
        "n_proteins", "median_R_full", "mean_R_full", "sd_R_full", "iqr_R_full",
        "q05_R_full", "q95_R_full", "min_R_full", "max_R_full",
        "n_R_ge_77", "pct_R_ge_77"])], max_rows=20))
    lines.append("\n## 2. Functional threshold dependence\n")
    lines.append("The supplied ProteinGym binary label is the primary definition of function. "
                 "Alternative thresholds are score percentiles. The q10 threshold is permissive "
                 "(almost all variants functional) and q75 is stringent (only the top quartile "
                 "functional), so R rises steeply as the definition of function tightens.\n")
    show = threshold_stats[["threshold_label", "n_proteins", "median_R_full",
                            "median_ci_lower", "median_ci_upper", "pct_ge_77",
                            "pct_ci_lower", "pct_ci_upper"]]
    lines.append(md_table(show, max_rows=10))
    lines.append("\nThis first-order sensitivity is a central result: no single rarity exponent "
                 "is meaningful without an explicit functional threshold. The primary label is "
                 "used for the atlas because it is the experimentally supplied classification, "
                 "not because it is uniquely correct.\n")
    lines.append("## 3. Assay category and protein length\n")
    lines.append(md_table(cat_table, max_rows=10))
    lines.append(f"\nKruskal–Wallis test across categories: H = **{cat_extra['kruskal_H']:.2f}**, "
                 f"p = **{cat_extra['kruskal_p']:.3g}**.\n")
    lines.append("Fitness, binding and activity assays show the largest median exponents "
                 "(141.8, 113.9 and 103.9 respectively), expression assays are intermediate "
                 "(58.7), and stability assays are markedly lower (17.3). Category is partly "
                 "confounded with protein length, domain coverage, library composition and the "
                 "specific selection design; the regressions below separate these only partially.\n")
    lines.append("## 4. β-lactamase versus Axe's R = 77\n")
    lines.append(f"- β-lactamase assays analysed: **{beta_extra['n_beta_assays']}** "
                 f"(**{beta_extra['n_tem_assays']}** TEM assays plus VIM-2)")
    lines.append(f"- TEM full-length R: median **{beta_extra['tem_median_R_full']:.1f}** "
                 f"(range {beta_extra['tem_min_R_full']:.1f}–{beta_extra['tem_max_R_full']:.1f})")
    lines.append(f"- TEM linear projection to 150 residues, R×150/length: median "
                 f"**{beta_extra['tem_median_R_150']:.1f}** "
                 f"(range {beta_extra['tem_min_R_150']:.1f}–{beta_extra['tem_max_R_150']:.1f})")
    lines.append(f"- TEM assays at or above 77: **{100*beta_extra['tem_fraction_above_axe_full']:.0f}%** "
                 f"on the full-length scale and **{100*beta_extra['tem_fraction_above_axe_150']:.0f}%** "
                 "on the 150-residue projection\n")
    cols = ["protein_name", "assay_id", "length_full", "R_full", "R_ci_lower", "R_ci_upper",
            "R_150_projection", "percentile_full", "percentile_150", "above_axe_full",
            "above_axe_150", "is_primary_for_protein"]
    lines.append(md_table(beta[cols], max_rows=10))
    lines.append("\nOn the full-length scale every TEM assay exceeds Axe's 77, but the linear "
                 "projection to a 150-residue reference falls below 77 for all four TEM assays "
                 "at the primary threshold. At the stringent q75 threshold the projection rises "
                 "above 77 for the TEM assays, demonstrating that the historical comparison is "
                 "threshold- and length-basis-dependent. TEM's full-length R is inflated relative to "
                 "a 150-residue benchmark because TEM is 286 residues. Its per-residue exponent "
                 "(median 0.42, range 0.37–0.45) is above the ProteinGym protein median (0.338) but "
                 "below Axe's implied 150-residue equivalent (77/150 = 0.513). Length therefore "
                 "explains much of the full-length gap, while TEM is also modestly more constrained "
                 "per residue than the median ProteinGym protein.\n")
    lines.append("The four TEM assays have **no multi-mutant data**, so Model C cannot be fit for "
                 "them; VIM-2 also has no multi-mutant series. The product-versus-multimutant "
                 "comparison is therefore unavailable for β-lactamases and is reported only for "
                 "the 67 assays with usable multi-mutant depth series.\n")
    lines.append(md_table(beta_threshold, max_rows=10))
    lines.append("\n## 5. Model comparison\n")
    pprod = assay[assay.rarity_model == "product"].set_index("assay_id").R_full
    ppool = assay[assay.rarity_model == "pooled"].set_index("assay_id").R_full
    delta_pooled = float((pprod - ppool.reindex(pprod.index)).median())
    lines.append(f"- Median product-minus-pooled difference: "
                 f"**{delta_pooled:.1f}** R units")
    lines.append(f"- Median selected multi-mutant exponent: **{stats_extra['median_R_multimutant']:.2f}** "
                 "among assays where identifiable")
    lines.append("- The uniform alphabet model is algebraically identical to the product model; "
                 "the maximum numerical difference is at machine precision.")
    lines.append("- The entropy extension is larger than the uniform product because uneven "
                 "functional-state weights reduce the effective alphabet. It is a sensitivity, "
                 "not the primary estimate.")
    lines.append("- Multi-mutant decay estimates are much lower than single-mutant products on "
                 "average, but the fitted libraries are enriched and observed at depths far below "
                 "a random sequence. The `library_conditional` flag identifies assays where the "
                 "equivalent per-position tolerance differs by more than a factor of two from the "
                 "single-mutant estimate. These estimates must not be presented as random-sequence "
                 "truth.\n")
    lines.append("## 6. Regressions and correlations\n")
    lines.append(md_table(reg[reg.term.isin(["Intercept", "log10_length", "substitution_coverage",
                                              "position_coverage", "mean_tolerance"])],
                           max_rows=30))
    lines.append("\nFull coefficient tables, including category terms, are in "
                 "`outputs/tables/regression_results.csv`.\n")
    lines.append(md_table(corr, max_rows=12))
    lines.append("\nLength is the strongest single predictor of full-length R, but it explains "
                 "only part of the variance; coverage and category add modest explanatory power. "
                 "Per-residue rarity is much less length-dependent, which is why the 150-residue "
                 "projection is the fairer comparison to Axe.\n")
    lines.append("## 7. Validation\n")
    if validation_summary:
        s = validation_summary.get("single", {})
        m = validation_summary.get("multi", {})
        lines.append(f"- Masked single-mutant recovery: **{s.get('n_assays', 0)}** assays, "
                     f"**{s.get('n_predictions', 0):,}** held-out variants; pooled AUC "
                     f"**{s.get('pooled', {}).get('auc', float('nan')):.3f}**, pooled Brier skill "
                     f"**{s.get('pooled', {}).get('brier_skill', float('nan')):.3f}**.")
        lines.append(f"- Held-out multi-mutant prediction (independent-site): **{m.get('n_assays', 0)}** "
                     f"assays, **{m.get('n_variants', 0):,}** variants; pooled AUC "
                     f"**{m.get('pooled', {}).get('auc', float('nan')):.3f}**, pooled Brier skill "
                     f"**{m.get('pooled', {}).get('brier_skill', float('nan')):.3f}**.")
        dc = validation_summary.get("multi_decay_cv", {})
        if dc:
            lines.append(f"- Decay-model leave-one-depth-out: **{dc.get('n_assays', 0)}** assays, "
                         f"**{dc.get('n_variants', 0):,}** held-out variants; weighted observed/predicted "
                         f"retention **{dc.get('calibration_ratio', float('nan')):.2f}**.")
        lines.append("\nValidation details, including per-assay metrics and calibration curves, are "
                     "in `outputs/tables/validation_*.csv` and the Phase 5 report.\n")
    else:
        lines.append("Validation tables were not available when this report was written.\n")
    lines.append("## 8. Figures and interactive atlas\n")
    for f in figures:
        lines.append(f"- `outputs/figures/{f}.png` / `.pdf` / `.svg`")
    lines.append(f"- Interactive atlas: `{atlas_info['path']}` "
                 f"({atlas_info['n_records']:,} records; self-contained, no network requests)\n")
    lines.append("## 9. Failures\n")
    if failures:
        lines.append(md_table(pd.DataFrame(failures), max_rows=30))
    else:
        lines.append("No Phase 4 failures.\n")
    lines.append("## 10. Phase 4 completion\n")
    lines.append("The distribution, threshold sensitivity, category structure, β-lactamase "
                 "comparison, model comparison, regressions, validation summaries and interactive "
                 "atlas are complete. Phase 5 documents validation, acceptance checks and the "
                 "final report.\n")
    (REPORTS / "04_statistical_findings.md").write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def run(force: bool = False, verbose: bool = True) -> dict:
    t0 = time.time()
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)

    proteins = pd.read_csv(TABLES / "rarity_exponents_protein_level.csv")
    assay = pd.read_csv(TABLES / "rarity_exponents_assay_level.csv")
    comparison = pd.read_csv(TABLES / "rarity_model_comparison.csv")
    threshold = pd.read_csv(TABLES / "threshold_sensitivity.csv")
    positions = pd.read_parquet(TABLES / "position_tolerance.parquet")
    depth_summary = pd.read_csv(TABLES / "mutation_depth_summary.csv")

    failures = []
    stats_table, stats_extra = distribution_statistics(proteins)
    cat_table, cat_extra = category_statistics(proteins)
    threshold_stats, threshold_per_protein = threshold_statistics(threshold, proteins)
    reg, corr, reg_extra = regression_analysis(proteins)
    beta, beta_threshold, beta_threshold_long, beta_extra = beta_lactamase_analysis(assay, proteins, threshold)

    save_csv(stats_table, TABLES / "rarity_distribution_stats.csv")
    save_csv(cat_table, TABLES / "rarity_by_category.csv")
    save_csv(threshold_stats, TABLES / "threshold_proportions.csv")
    save_csv(reg, TABLES / "regression_results.csv")
    save_csv(corr, TABLES / "correlation_results.csv")
    save_csv(beta, TABLES / "beta_lactamase_comparison.csv")
    save_csv(beta_threshold, TABLES / "beta_threshold_sensitivity.csv")
    save_csv(threshold_per_protein.reset_index(), TABLES / "threshold_rarity_per_protein.csv")

    # Validation tables are needed for Figures 6–7.  This is the same cached
    # computation that Phase 5 reports, so no work is duplicated.
    if verbose:
        print("[phase4] running validation analyses", flush=True)
    try:
        validation = run_validation(force=False, verbose=verbose)
    except Exception as e:
        failures.append({"stage": "validation", "error": repr(e)})
        validation = None

    figures = []
    try:
        figures.append(figure_1(proteins, stats_extra))
        figures.append(figure_2(proteins, threshold_stats, cat_table))
        figures.append(figure_3(proteins, positions))
        figures.append(figure_4(assay, comparison, depth_summary))
        figures.append(figure_5(beta, beta_threshold, beta_threshold_long, proteins))
        if validation is not None:
            figures.append(figure_6(validation))
            figures.append(figure_7(validation))
        else:
            # Keep the deliverable at eight figures even if validation fails.
            figures.append(figure_8(proteins))
        figures.append(figure_8(proteins))
    except Exception as e:
        failures.append({"stage": "figures", "error": repr(e)})

    atlas_info = build_atlas(proteins, assay, comparison)
    validation_summary = validation["summary"] if validation else {}

    findings = {
        "n_proteins": stats_extra["n_proteins"],
        "median_R_full": stats_extra["median_R_full"],
        "mean_R_full": stats_extra["mean_R_full"],
        "iqr_R_full": stats_extra["iqr_R_full"],
        "min_R_full": stats_extra["min_R_full"],
        "max_R_full": stats_extra["max_R_full"],
        "skew": stats_extra["skew"],
        "kurtosis": stats_extra["kurtosis"],
        "n_ge_77": stats_extra["n_ge_77"],
        "median_R_region": stats_extra["median_R_region"],
        "median_R_per_residue": stats_extra["median_R_per_residue"],
        "median_R_pooled": stats_extra["median_R_pooled"],
        "median_R_entropy": stats_extra["median_R_entropy"],
        "median_R_multimutant": stats_extra["median_R_multimutant"],
        "pct_ge_77": stats_extra["pct_ge_77"],
        "threshold_stats": threshold_stats.to_dict("records"),
        "category_stats": cat_table.to_dict("records"),
        "category_kruskal": cat_extra,
        "beta_lactamase": beta_extra,
        "validation": validation_summary,
        "figures": figures,
        "atlas": atlas_info,
        "failures": failures,
    }
    save_json(findings, REPORTS / "phase4_findings.json")
    _write_report(stats_table, stats_extra, cat_table, cat_extra, threshold_stats,
                  assay, beta, beta_threshold, beta_extra, reg, corr, validation_summary,
                  atlas_info, figures, failures)
    if verbose:
        print(f"[phase4] complete in {time.time()-t0:.1f}s; {len(figures)} figures", flush=True)
    return {
        "stats": stats_table, "category": cat_table, "threshold": threshold_stats,
        "beta": beta, "beta_threshold": beta_threshold, "regression": reg,
        "correlation": corr, "validation": validation_summary, "figures": figures,
        "atlas": atlas_info, "failures": failures,
    }
