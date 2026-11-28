# SPDX-License-Identifier: MIT
"""Multi-mutant functional-decay models and global Hamming-distance integration."""
from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp

LOG10 = np.log(10.0)
LOG_19_20 = np.log(19.0 / 20.0)
LOG_1_20 = np.log(1.0 / 20.0)


def decay_logp(kind: str, theta, d):
    """Log functional retention for mutation depth *d*."""
    d = np.asarray(d, float)
    if kind == "exponential":
        a = float(theta[0])
        return -a * d
    if kind == "stretched":
        a, b = float(theta[0]), float(theta[1])
        return -a * np.power(d, b)
    if kind == "quadratic":
        a, b = float(theta[0]), float(theta[1])
        return -a * d - b * d * d
    raise ValueError(f"unknown decay model {kind!r}")


def _nll(kind, theta, d, k, n):
    lp = np.clip(decay_logp(kind, theta, d), -700.0, -1e-12)
    # log(1 - exp(lp)) computed stably.
    log1m = np.log(-np.expm1(lp))
    return -float(np.sum(k * lp + (n - k) * log1m))


def fit_decay(kind: str, d, k, n, ridge: float = 1e-9):
    """Fit one decay model by binomial maximum likelihood."""
    d = np.asarray(d, float)
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    mask = np.isfinite(d) & np.isfinite(k) & np.isfinite(n) & (n > 0)
    d, k, n = d[mask], k[mask], n[mask]
    if len(d) == 0:
        return None
    if kind == "exponential":
        bounds = [(1e-7, 20.0)]
        starts = [[0.05], [0.2], [0.5], [1.0], [2.0], [5.0]]
    elif kind == "stretched":
        bounds = [(1e-7, 20.0), (0.05, 3.0)]
        starts = [[0.05, 1.0], [0.2, 1.0], [0.5, 1.0], [1.0, 0.7],
                  [1.0, 1.5], [2.0, 0.5], [0.5, 2.0]]
    elif kind == "quadratic":
        bounds = [(0.0, 20.0), (0.0, 2.0)]
        starts = [[0.05, 1e-5], [0.2, 1e-4], [0.5, 1e-3],
                  [1.0, 1e-5], [0.05, 0.01], [0.5, 0.01]]
    else:
        raise ValueError(kind)

    def objective(theta):
        return _nll(kind, theta, d, k, n) + ridge * float(np.sum(np.asarray(theta, float) ** 2))

    best = None
    for x0 in starts:
        try:
            res = minimize(
                objective, np.asarray(x0, float), method="L-BFGS-B",
                bounds=bounds, options={"maxiter": 600, "ftol": 1e-11},
            )
            if np.isfinite(res.fun) and (best is None or res.fun < best.fun):
                best = res
        except Exception:
            continue
    if best is None:
        return None
    theta = np.asarray(best.x, float)
    train_nll = _nll(kind, theta, d, k, n)
    n_params = len(theta)
    n_obs = len(d)
    aic = 2 * n_params + 2 * train_nll
    bic = np.log(max(n_obs, 1)) * n_params + 2 * train_nll
    return {
        "model": kind,
        "theta": theta.tolist(),
        "train_nll": float(train_nll),
        "train_nll_per_variant": float(train_nll / max(n.sum(), 1)),
        "converged": bool(best.success),
        "n_params": int(n_params),
        "n_depths": int(n_obs),
        "aic": float(aic),
        "bic": float(bic),
    }


def _binomial_nll(k, n, lp):
    lp = np.clip(lp, -700.0, -1e-12)
    return float(-(k * lp + (n - k) * np.log(-np.expm1(lp))))


def cv_nll(kind: str, d, k, n):
    """Leave-one-depth-out predictive binomial NLL."""
    d = np.asarray(d, float)
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    if len(d) < 3:
        return None
    total = 0.0
    total_n = 0.0
    folds = []
    for held in range(len(d)):
        mask = np.arange(len(d)) != held
        if mask.sum() < 2:
            return None
        fit = fit_decay(kind, d[mask], k[mask], n[mask])
        if fit is None:
            return None
        lp = float(decay_logp(kind, fit["theta"], np.array([d[held]]))[0])
        nll = _binomial_nll(k[held], n[held], lp)
        total += nll
        total_n += n[held]
        folds.append({
            "held_depth": int(d[held]),
            "n": int(n[held]),
            "observed": float(k[held] / n[held]),
            "predicted": float(np.exp(np.clip(lp, -700, 0))),
            "nll": float(nll),
        })
    return {
        "model": kind,
        "cv_nll": float(total),
        "cv_nll_per_variant": float(total / max(total_n, 1)),
        "folds": folds,
    }


def global_log_probability(kind: str, theta, L: int) -> float:
    """log P_global under the uniform 20-letter Hamming-distance ensemble."""
    L = int(L)
    logw = hamming_log_weights(L)
    d = np.arange(0, L + 1, dtype=float)
    logf = decay_logp(kind, theta, d)
    return float(logsumexp(logw + logf))


@lru_cache(maxsize=512)
def hamming_log_weights(L: int) -> np.ndarray:
    """Log probability of exactly d differences under a uniform 20-letter ensemble."""
    L = int(L)
    d = np.arange(0, L + 1, dtype=float)
    return (
        gammaln(L + 1) - gammaln(d + 1) - gammaln(L - d + 1)
        + d * LOG_19_20 + (L - d) * LOG_1_20
    )


def global_rarity(kind: str, theta, L: int) -> float:
    logp = global_log_probability(kind, theta, L)
    if not np.isfinite(logp):
        return float("inf")
    return float(-logp / LOG10)


def equivalent_tolerance(kind: str, theta, L: int) -> float:
    """Homogeneous per-position p that reproduces the global integral.

    p_eq = P_global**(1/L), q_eq = (20 p_eq - 1)/19.
    """
    logp = global_log_probability(kind, theta, L)
    p_eq = float(np.exp(logp / L))
    q_eq = (20.0 * p_eq - 1.0) / 19.0
    return q_eq


def hamming_normalisation(L: int) -> float:
    """Sum of the Hamming-distance probability weights (should be 1)."""
    d = np.arange(0, L + 1, dtype=float)
    logw = (
        gammaln(L + 1) - gammaln(d + 1) - gammaln(L - d + 1)
        + d * LOG_19_20 + (L - d) * LOG_1_20
    )
    return float(np.exp(logsumexp(logw)))


def fit_all_models(depth_n: dict, depth_k: dict, min_n: int = 10):
    """Fit identifiable decay models and select a primary model.

    Two-parameter models require at least three measured depths.  Selection uses
    leave-one-depth-out predictive likelihood when possible; otherwise AICc.
    """
    depths = np.array(sorted(int(x) for x in depth_n if int(x) >= 1 and depth_n[int(x)] >= min_n), dtype=float)
    if len(depths) == 0:
        return [], None, {}
    k = np.array([depth_k.get(int(x), 0) for x in depths], float)
    n = np.array([depth_n[int(x)] for x in depths], float)
    if not np.any(depths > 1):
        return [], None, {}
    models = ["exponential"]
    if len(depths) >= 3:
        models += ["stretched", "quadratic"]
    fits = []
    cv = {}
    for kind in models:
        fit = fit_decay(kind, depths, k, n)
        if fit is None:
            continue
        fit["max_depth"] = int(depths.max())
        fit["target_depth"] = float(0.95 * max(depths.max(), 1))
        if len(depths) >= 3:
            c = cv_nll(kind, depths, k, n)
            if c is not None:
                cv[kind] = c
                fit["cv_nll"] = c["cv_nll"]
                fit["cv_nll_per_variant"] = c["cv_nll_per_variant"]
                fit["selection_nll_per_variant"] = c["cv_nll_per_variant"]
                fit["selection"] = "leave-one-depth-out"
                fit["folds"] = c["folds"]
        if "selection_nll_per_variant" not in fit:
            n_obs = len(depths)
            aicc = fit["aic"] + (2 * fit["n_params"] * (fit["n_params"] + 1)) / max(n_obs - fit["n_params"] - 1, 1)
            fit["aicc"] = float(aicc)
            fit["selection_nll_per_variant"] = float(fit["train_nll_per_variant"])
            fit["selection"] = "aicc"
        fits.append(fit)
    if not fits:
        return [], None, {}
    primary = min(fits, key=lambda x: (x["selection_nll_per_variant"], x["n_params"]))
    return fits, primary, cv


def bootstrap_decay(kind: str, theta, d, k, n, L: int, n_boot: int = 200, seed: int = 20261111):
    """Parametric binomial bootstrap of a fitted decay model and global R."""
    d = np.asarray(d, float)
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    rng = np.random.default_rng(seed)
    p = np.exp(np.clip(decay_logp(kind, theta, d), -700, 0))
    draws = np.empty(int(n_boot), dtype=float)
    ok = 0
    for b in range(int(n_boot)):
        kb = rng.binomial(n.astype(int), np.clip(p, 1e-12, 1 - 1e-12))
        fit = fit_decay(kind, d, kb, n)
        if fit is None:
            draws[b] = np.nan
            continue
        draws[b] = global_rarity(kind, fit["theta"], L)
        ok += 1
    return {"draws": draws, "n_success": ok, "n_boot": int(n_boot)}
