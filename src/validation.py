# SPDX-License-Identifier: MIT
"""Validation analyses shared by the figure and reporting phases.

Two independent strategies are implemented:

A. Masked single-mutant recovery.  Five-fold cross-validation over measured
   single substitutions.  Position tolerance is re-estimated on four folds and
   used to predict the functional outcome of the held-out fold.

B. Held-out multi-mutant prediction.  Multi-mutant variants are never used to
   estimate single-mutant position tolerance.  Their functional outcomes are
   predicted from the single-mutant product model under an independence
   assumption, and (where at least three mutation depths exist) from a decay
   model fitted with one depth held out.
"""
from __future__ import annotations

import hashlib
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import brier_score_loss, log_loss, roc_auc_score

from .config import CHECKPOINTS, TABLES, SEED, N_BOOT
from .decay import fit_all_models
from .parsing import AA_INDEX, MUT_RE, load_parsed
from .tolerance import fit_beta_binomial
from .utils import locate, save_csv, save_json

N_FOLDS = 5
MULTI_MIN_VARIANTS = 100
MULTI_MIN_DEPTHS = 2


def _safe_auc(y, p):
    y = np.asarray(y, int)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(roc_auc_score(y, p))


def _safe_logloss(y, p):
    y = np.asarray(y, int)
    p = np.clip(np.asarray(p, float), 1e-12, 1 - 1e-12)
    return float(log_loss(y, p, labels=[0, 1]))


def _calibration_slope(y, p):
    """Logistic calibration slope of outcome on logit(prediction)."""
    y = np.asarray(y, int)
    p = np.clip(np.asarray(p, float), 1e-6, 1 - 1e-6)
    if len(np.unique(y)) < 2:
        return float("nan")
    try:
        import statsmodels.api as sm
        x = np.column_stack([np.ones(len(p)), np.log(p / (1 - p))])
        fit = sm.GLM(y, x, family=sm.families.Binomial()).fit()
        return float(fit.params[1])
    except Exception:
        return float("nan")


def _metrics(y, p, baseline=None):
    y = np.asarray(y, int)
    p = np.clip(np.asarray(p, float), 1e-12, 1 - 1e-12)
    if baseline is None:
        baseline = float(np.mean(y))
    baseline = float(np.clip(baseline, 1e-9, 1 - 1e-9))
    brier = float(np.mean((p - y) ** 2))
    brier_base = float(np.mean((baseline - y) ** 2))
    return {
        "n": int(len(y)),
        "n_functional": int(y.sum()),
        "observed": float(y.mean()) if len(y) else float("nan"),
        "mean_predicted": float(p.mean()) if len(p) else float("nan"),
        "auc": _safe_auc(y, p),
        "brier": brier,
        "brier_baseline": brier_base,
        "brier_skill": float(1 - brier / brier_base) if brier_base > 0 else float("nan"),
        "log_loss": _safe_logloss(y, p),
        "calibration_slope": _calibration_slope(y, p),
    }


# ---------------------------------------------------------------------------
# Validation A: masked single-mutant recovery
# ---------------------------------------------------------------------------

def _single_fold_predictions(parsed, folds: int, seed: int):
    pos = np.asarray(parsed["single_pos"], int)
    y = np.asarray(parsed["single_y"], int)
    n_var = len(pos)
    if n_var < 20:
        return None
    rng = np.random.default_rng(seed)
    order = rng.permutation(n_var)
    fold_id = np.empty(n_var, int)
    fold_id[order] = np.arange(n_var) % int(folds)
    pred = np.full(n_var, np.nan, float)
    for k in range(int(folds)):
        train = fold_id != k
        test = ~train
        if not test.any() or not train.any():
            continue
        tp, ty = pos[train], y[train]
        positions = np.unique(tp)
        n = np.bincount(tp, minlength=int(positions.max()) + 1)[positions].astype(float)
        s = np.bincount(tp, weights=ty, minlength=int(positions.max()) + 1)[positions].astype(float)
        n = np.minimum(n, 19.0)
        s = np.minimum(s, n)
        prior = fit_beta_binomial(s, n)
        complete = n >= 19
        q = np.where(complete, s / np.maximum(n, 1), (s + prior[0]) / (n + prior[0] + prior[1]))
        q = np.clip(q, 0.0, 1.0)
        q_map = dict(zip(positions.tolist(), q.tolist()))
        q_fallback = float(np.mean(q)) if len(q) else float(np.mean(ty))
        for j in np.where(test)[0]:
            qj = q_map.get(int(pos[j]), q_fallback)
            pred[j] = (1.0 + 19.0 * qj) / 20.0
    ok = np.isfinite(pred)
    return {
        "position": pos[ok],
        "y": y[ok],
        "p": np.clip(pred[ok], 1e-12, 1 - 1e-12),
        "fold": fold_id[ok],
        "n_total": int(n_var),
    }


def run_single_validation(force: bool = False, verbose: bool = True):
    out_dir = CHECKPOINTS / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)
    pred_path = out_dir / "single_predictions.parquet"
    assay_path = TABLES / "validation_single_mutant.csv"
    if pred_path.exists() and assay_path.exists() and not force:
        return {
            "predictions": pd.read_parquet(pred_path),
            "assays": pd.read_csv(assay_path),
        }

    summary = pd.read_csv(TABLES / "assay_tolerance_summary.csv")
    summary = summary[summary.eligibility_tier.isin(["A", "B", "C"])]
    pred_frames = []
    rows = []
    for i, (_, srow) in enumerate(summary.iterrows()):
        ident = srow["assay_id"]
        try:
            parsed = load_parsed(CHECKPOINTS / "parsed" / f"{ident}.npz")
            # Use a deterministic per-assay seed derived from the master seed.
            digest = hashlib.sha256(ident.encode()).hexdigest()[:8]
            seed = SEED + int(digest, 16) % 1_000_000
            res = _single_fold_predictions(parsed, N_FOLDS, seed)
        except Exception as e:
            rows.append({"assay_id": ident, "error": repr(e)})
            continue
        if res is None:
            continue
        frame = pd.DataFrame({
            "assay_id": ident,
            "uniprot_id": srow["uniprot_id"],
            "protein_name": srow["protein_name"],
            "assay_category": srow["assay_category"],
            "eligibility_tier": srow["eligibility_tier"],
            "position": res["position"],
            "fold": res["fold"],
            "y": res["y"],
            "p": res["p"],
        })
        pred_frames.append(frame)
        m = _metrics(res["y"], res["p"], baseline=float(np.mean(res["y"])))
        rows.append({
            "assay_id": ident,
            "uniprot_id": srow["uniprot_id"],
            "protein_name": srow["protein_name"],
            "assay_category": srow["assay_category"],
            "eligibility_tier": srow["eligibility_tier"],
            "beta_lactamase": bool(srow["beta_lactamase"]),
            "n_single": int(res["n_total"]),
            **m,
        })
        if verbose and (i + 1) % 40 == 0:
            print(f"[validation-single] {i+1}/{len(summary)} assays", flush=True)

    predictions = pd.concat(pred_frames, ignore_index=True) if pred_frames else pd.DataFrame()
    assays = pd.DataFrame(rows)
    if len(predictions):
        predictions.to_parquet(pred_path, index=False)
    save_csv(assays, assay_path)
    return {"predictions": predictions, "assays": assays}


# ---------------------------------------------------------------------------
# Validation B: held-out multi-mutant prediction
# ---------------------------------------------------------------------------

def _q_map_from_checkpoint(assay_id: str):
    with np.load(CHECKPOINTS / "phase2" / f"{assay_id}.npz", allow_pickle=False) as z:
        positions = np.asarray(z["positions"], int)
        q = np.asarray(z["q"], float)
    return dict(zip(positions.tolist(), q.tolist())), float(np.mean(q)) if len(q) else 0.5


def _parse_multimutant_rows(zf, member: str, ref: str, q_map: dict, q_fallback: float):
    """Parse multi-mutant rows and compute independent-site predictions."""
    cols = ["mutant", "DMS_score_bin"]
    depths, ys, logps = [], [], []
    for chunk in pd.read_csv(zf.open(member), usecols=cols, chunksize=50000):
        for mut, y in zip(chunk["mutant"].astype(str), chunk["DMS_score_bin"]):
            if y not in (0, 1):
                continue
            toks = str(mut).strip().split(":")
            if len(toks) < 2:
                continue
            positions = []
            bad = False
            for tok in toks:
                m = MUT_RE.fullmatch(tok)
                if not m:
                    bad = True
                    break
                a, p, b = m.groups()
                p = int(p) - 1
                if p < 0 or p >= len(ref) or ref[p] != a or a == b:
                    bad = True
                    break
                positions.append(p)
            if bad or len(positions) < 2 or len(set(positions)) != len(positions):
                continue
            lp = 0.0
            for p in positions:
                qj = q_map.get(p, q_fallback)
                pj = (1.0 + 19.0 * qj) / 20.0
                lp += np.log(np.clip(pj, 1e-12, 1.0))
            depths.append(len(positions))
            ys.append(int(y))
            logps.append(lp)
    return np.asarray(depths, int), np.asarray(ys, int), np.asarray(logps, float)


def _decay_cv_predictions(parsed, primary):
    depth_n = {int(k): int(v) for k, v in parsed["depth_n"].items()}
    depth_k = {int(k): int(v) for k, v in parsed["depth_k"].items()}
    fits, selected, cv = fit_all_models(depth_n, depth_k, min_n=10)
    if selected is None or "folds" not in selected:
        return None
    folds = selected["folds"]
    return pd.DataFrame({
        "held_depth": [f["held_depth"] for f in folds],
        "n": [f["n"] for f in folds],
        "observed": [f["observed"] for f in folds],
        "predicted": [f["predicted"] for f in folds],
        "model": selected["model"],
    })


def run_multi_validation(force: bool = False, verbose: bool = True):
    out_dir = CHECKPOINTS / "validation"
    out_dir.mkdir(parents=True, exist_ok=True)
    pred_path = out_dir / "multi_predictions.parquet"
    depth_path = TABLES / "validation_multimutant_by_depth.csv"
    assay_path = TABLES / "validation_multimutant.csv"
    decay_path = TABLES / "validation_decay_cv.csv"
    if pred_path.exists() and assay_path.exists() and depth_path.exists() and not force:
        return {
            "predictions": pd.read_parquet(pred_path),
            "assays": pd.read_csv(assay_path),
            "by_depth": pd.read_csv(depth_path),
            "decay_cv": pd.read_csv(decay_path) if decay_path.exists() else pd.DataFrame(),
        }

    summary = pd.read_csv(TABLES / "assay_tolerance_summary.csv")
    cand = summary[
        (summary.n_multiple_mutants >= MULTI_MIN_VARIANTS)
        & (summary.max_depth >= MULTI_MIN_DEPTHS)
        & (summary.eligibility_tier.isin(["A", "B", "C"]))
    ].copy()
    meta = pd.read_csv(locate("DMS_substitutions.csv"))
    meta = meta.set_index("DMS_id")
    zpath = locate("DMS_ProteinGym_substitutions.zip")
    pred_frames = []
    assay_rows = []
    depth_rows = []
    decay_rows = []

    with zipfile.ZipFile(zpath) as zf:
        members = {Path(n).name: n for n in zf.namelist() if n.endswith(".csv")}
        for i, (_, srow) in enumerate(cand.iterrows()):
            ident = srow["assay_id"]
            try:
                member = members[meta.loc[ident, "DMS_filename"]]
                ref = str(meta.loc[ident, "target_seq"])
                q_map, q_fallback = _q_map_from_checkpoint(ident)
                d, y, logp = _parse_multimutant_rows(zf, member, ref, q_map, q_fallback)
            except Exception as e:
                assay_rows.append({"assay_id": ident, "error": repr(e)})
                continue
            if len(d) == 0:
                continue
            p = np.clip(np.exp(np.clip(logp, -700, 0)), 1e-12, 1 - 1e-12)
            pred_frames.append(pd.DataFrame({
                "assay_id": ident,
                "uniprot_id": srow["uniprot_id"],
                "protein_name": srow["protein_name"],
                "assay_category": srow["assay_category"],
                "eligibility_tier": srow["eligibility_tier"],
                "depth": d,
                "y": y,
                "p_independent": p,
            }))
            p0 = float(srow["single_functional_fraction"])
            m = _metrics(y, p, baseline=p0)
            assay_rows.append({
                "assay_id": ident,
                "uniprot_id": srow["uniprot_id"],
                "protein_name": srow["protein_name"],
                "assay_category": srow["assay_category"],
                "eligibility_tier": srow["eligibility_tier"],
                "beta_lactamase": bool(srow["beta_lactamase"]),
                "n_multi": int(len(y)),
                "max_depth": int(d.max()),
                "single_functional_fraction": p0,
                **m,
            })
            for dd in np.unique(d):
                mask = d == dd
                depth_rows.append({
                    "assay_id": ident,
                    "uniprot_id": srow["uniprot_id"],
                    "depth": int(dd),
                    "n": int(mask.sum()),
                    "observed": float(y[mask].mean()),
                    "mean_predicted": float(p[mask].mean()),
                    "calibration_ratio": float(y[mask].mean() / max(p[mask].mean(), 1e-12)),
                })
            # Decay cross-validation where identifiable.
            try:
                parsed = load_parsed(CHECKPOINTS / "parsed" / f"{ident}.npz")
                dc = _decay_cv_predictions(parsed, None)
                if dc is not None:
                    for _, r in dc.iterrows():
                        nn = max(int(r["n"]), 1)
                        obs = float(r["observed"])
                        pred = float(np.clip(r["predicted"], 1e-12, 1 - 1e-12))
                        ll = -(nn * obs * np.log(pred) + nn * (1 - obs) * np.log(1 - pred))
                        decay_rows.append({
                            "assay_id": ident,
                            "uniprot_id": srow["uniprot_id"],
                            "model": r["model"],
                            "held_depth": int(r["held_depth"]),
                            "n": nn,
                            "observed": obs,
                            "predicted": pred,
                            "log_loss": float(ll),
                        })
            except Exception:
                pass
            if verbose and (i + 1) % 20 == 0:
                print(f"[validation-multi] {i+1}/{len(cand)} assays", flush=True)

    predictions = pd.concat(pred_frames, ignore_index=True) if pred_frames else pd.DataFrame()
    assays = pd.DataFrame(assay_rows)
    by_depth = pd.DataFrame(depth_rows)
    decay_cv = pd.DataFrame(decay_rows)
    if len(predictions):
        predictions.to_parquet(pred_path, index=False)
    save_csv(assays, assay_path)
    save_csv(by_depth, depth_path)
    if len(decay_cv):
        save_csv(decay_cv, decay_path)
    return {"predictions": predictions, "assays": assays, "by_depth": by_depth, "decay_cv": decay_cv}


# ---------------------------------------------------------------------------
# Aggregate summaries
# ---------------------------------------------------------------------------

def _bootstrap_metric(values, func, n_boot: int = 2000, seed: int = SEED):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return {"value": float("nan"), "ci_lower": float("nan"), "ci_upper": float("nan"), "n": 0}
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot, float)
    for b in range(n_boot):
        draws[b] = func(rng.choice(v, size=len(v), replace=True))
    return {
        "value": float(func(v)),
        "ci_lower": float(np.quantile(draws, 0.025)),
        "ci_upper": float(np.quantile(draws, 0.975)),
        "n": int(len(v)),
    }


def summarize_validation(single=None, multi=None):
    out = {}
    if single is not None:
        a = single["assays"]
        p = single["predictions"]
        valid = a[a["auc"].notna()] if "auc" in a else a
        pooled = _metrics(p["y"].values, p["p"].values) if len(p) else {}
        out["single"] = {
            "n_assays": int(len(valid)),
            "n_predictions": int(len(p)),
            "pooled": pooled,
            "mean_assay_auc": _bootstrap_metric(valid["auc"], np.nanmean),
            "median_assay_auc": _bootstrap_metric(valid["auc"], np.nanmedian),
            "mean_brier_skill": _bootstrap_metric(valid["brier_skill"], np.nanmean),
            "median_brier_skill": _bootstrap_metric(valid["brier_skill"], np.nanmedian),
            "mean_calibration_slope": _bootstrap_metric(valid["calibration_slope"], np.nanmean),
        }
    if multi is not None:
        a = multi["assays"]
        p = multi["predictions"]
        valid = a[a["n"].notna()] if "n" in a else a
        pooled = _metrics(p["y"].values, p["p_independent"].values) if len(p) else {}
        out["multi"] = {
            "n_assays": int(len(valid)),
            "n_variants": int(len(p)),
            "pooled": pooled,
            "mean_assay_auc": _bootstrap_metric(valid["auc"], np.nanmean),
            "median_assay_auc": _bootstrap_metric(valid["auc"], np.nanmedian),
            "mean_brier_skill": _bootstrap_metric(valid["brier_skill"], np.nanmean),
            "median_brier_skill": _bootstrap_metric(valid["brier_skill"], np.nanmedian),
            "mean_calibration_slope": _bootstrap_metric(valid["calibration_slope"], np.nanmean),
        }
        dc = multi.get("decay_cv", pd.DataFrame())
        if len(dc):
            n = dc["n"].sum()
            obs = float((dc["observed"] * dc["n"]).sum() / n)
            pred = float((dc["predicted"] * dc["n"]).sum() / n)
            out["multi_decay_cv"] = {
                "n_assays": int(dc.assay_id.nunique()),
                "n_variants": int(n),
                "weighted_observed": obs,
                "weighted_predicted": pred,
                "calibration_ratio": float(obs / pred) if pred > 0 else float("nan"),
                "models": dc.model.value_counts().to_dict(),
            }
    return out


def run_all(force: bool = False, verbose: bool = True):
    single = run_single_validation(force=force, verbose=verbose)
    multi = run_multi_validation(force=force, verbose=verbose)
    summary = summarize_validation(single, multi)
    save_json(summary, TABLES / "validation_summary.json")
    return {"single": single, "multi": multi, "summary": summary}
