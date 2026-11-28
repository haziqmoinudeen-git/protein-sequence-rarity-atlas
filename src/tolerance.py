# SPDX-License-Identifier: MIT
"""Empirical mutation-tolerance estimation and bootstrap uncertainty.

Notation
--------
q_i : probability that a *random alternative* amino acid at position i is functional.
p_i : probability that a *random amino acid* (reference included) is functional,
      p_i = (1 + 19 q_i) / 20.
r_i : position rarity contribution, r_i = -log10(p_i).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.special import betaln, gammaln
from scipy.stats import beta as beta_dist


def fit_beta_binomial(s: np.ndarray, n: np.ndarray) -> tuple[float, float]:
    """Empirical-Bayes beta-binomial prior for alternative-state tolerance.

    The prior is fitted across positions within one assay and one threshold.
    Complete 19-alternative positions dominate the point estimate; the prior
    supplies partial pooling for sparsely measured positions.
    """
    s = np.asarray(s, float)
    n = np.asarray(n, float)
    mask = np.isfinite(s) & np.isfinite(n) & (n > 0)
    s, n = s[mask], n[mask]
    if len(s) == 0:
        return 1.0, 1.0
    if np.all(n >= 19):
        return 1.0, 1.0

    def nll(logab):
        a, b = np.exp(logab)
        if not np.isfinite(a) or not np.isfinite(b) or a <= 0 or b <= 0:
            return 1e100
        ll = np.sum(
            gammaln(s + a) + gammaln(n - s + b) - gammaln(n + a + b)
            - gammaln(a) - gammaln(b) + gammaln(a + b)
        )
        return -float(ll)

    p0 = float(np.clip(s.sum() / max(n.sum(), 1), 1e-4, 1 - 1e-4))
    # A modest grid of starts makes the tiny optimisation robust.
    starts = [
        np.log([max(p0 * 2, 0.05), max((1 - p0) * 2, 0.05)]),
        np.log([1.0, 1.0]),
        np.log([0.5, 0.5]),
        np.log([2.0, 2.0]),
        np.log([0.2, 2.0]),
        np.log([2.0, 0.2]),
        np.log([5.0, 1.0]),
        np.log([1.0, 5.0]),
    ]
    best = None
    for x0 in starts:
        try:
            res = minimize(
                nll, x0, method="L-BFGS-B",
                bounds=[(-7.0, 7.0), (-7.0, 7.0)],
                options={"maxiter": 250, "ftol": 1e-10},
            )
            if np.isfinite(res.fun) and (best is None or res.fun < best.fun):
                best = res
        except Exception:
            continue
    if best is None or not np.all(np.isfinite(best.x)):
        return 1.0, 1.0
    a, b = np.exp(best.x)
    if not (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0):
        return 1.0, 1.0
    return float(a), float(b)


def position_counts(single_pos: np.ndarray, single_y: np.ndarray):
    """Aggregate unique single substitutions into per-position counts."""
    single_pos = np.asarray(single_pos, dtype=int)
    single_y = np.asarray(single_y, dtype=int)
    if len(single_pos) == 0:
        return (np.array([], int), np.array([], int), np.array([], int), np.array([], bool))
    positions = np.unique(single_pos)
    n = np.bincount(single_pos, minlength=int(positions.max()) + 1)[positions].astype(int)
    s = np.bincount(single_pos, weights=single_y, minlength=int(positions.max()) + 1)[positions].astype(int)
    # Guard against malformed duplicate annotations; the parser already dedupes.
    n = np.minimum(n, 19)
    s = np.minimum(s, n)
    complete = n >= 19
    return positions.astype(int), n, s, complete


def tolerance_estimates(n: np.ndarray, s: np.ndarray, prior: tuple[float, float]):
    """Point estimates and posterior summaries for each measured position."""
    n = np.asarray(n, float)
    s = np.asarray(s, float)
    a, b = prior
    complete = n >= 19
    q = np.where(complete, s / np.maximum(n, 1), (s + a) / (n + a + b))
    p = (1.0 + 19.0 * q) / 20.0
    r = -np.log10(np.clip(p, 1e-300, 1.0))
    # Posterior SD: binomial for complete scans, beta posterior otherwise.
    q_sd = np.where(
        complete,
        np.sqrt(np.clip(q * (1 - q), 0, None) / np.maximum(n, 1)),
        np.sqrt(np.clip(q * (1 - q), 0, None) / (n + a + b + 1)),
    )
    p_sd = 19.0 / 20.0 * q_sd
    q_lo = np.empty_like(q)
    q_hi = np.empty_like(q)
    for j in range(len(q)):
        if complete[j]:
            aa, bb = s[j] + 0.5, n[j] - s[j] + 0.5
        else:
            aa, bb = s[j] + a, n[j] - s[j] + b
        q_lo[j] = beta_dist.ppf(0.025, aa, bb)
        q_hi[j] = beta_dist.ppf(0.975, aa, bb)
    return {
        "q": q, "p": p, "r": r, "q_sd": q_sd, "p_sd": p_sd,
        "q_lower": q_lo, "q_upper": q_hi,
        "complete": complete,
        "k_alphabet": 1.0 + 19.0 * q,
    }


def product_rarity(
    n: np.ndarray,
    s: np.ndarray,
    in_region: np.ndarray,
    region_length: int,
    L: int,
    prior: tuple[float, float],
    n_boot: int = 200,
    seed: int = 20261111,
    return_draws: bool = True,
):
    """Position-specific product rarity with hierarchical gap imputation.

    Point estimates use the posterior mean at measured positions and mean
    imputation at unmeasured positions.  Bootstrap draws resample measurement
    outcomes and draw unmeasured-position tolerances from the empirical
    position-rarity distribution.
    """
    n = np.asarray(n, float)
    s = np.asarray(s, float)
    in_region = np.asarray(in_region, bool)
    N = len(n)
    if N == 0:
        return None
    est = tolerance_estimates(n, s, prior)
    p, r, q = est["p"], est["r"], est["q"]
    n_region = int(in_region.sum())
    n_all = int(N)
    if n_region == 0:
        in_region = np.ones(N, bool)
        n_region = n_all
    mean_r_region = float(np.mean(r[in_region]))
    mean_r_all = float(np.mean(r))
    R_region_obs = float(np.sum(r[in_region]))
    R_region = R_region_obs + (region_length - n_region) * mean_r_region
    R_full = float(np.sum(r)) + (L - n_all) * mean_r_all
    p_mean = float(np.mean(p))
    R_pooled_full = float(-L * np.log10(np.clip(p_mean, 1e-300, 1.0)))
    R_pooled_region = float(-region_length * np.log10(np.clip(np.mean(p[in_region]), 1e-300, 1.0)))

    out = {
        "n_positions": N,
        "n_positions_region": n_region,
        "prior_alpha": float(prior[0]),
        "prior_beta": float(prior[1]),
        "mean_q": float(np.mean(q)),
        "mean_tolerance": p_mean,
        "geometric_tolerance": float(np.exp(np.mean(np.log(np.clip(p, 1e-300, 1.0))))),
        "mean_rarity_per_position": float(np.mean(r)),
        "R_region_observed": R_region_obs,
        "R_region_plugin": float(R_region),
        "R_full_plugin": float(R_full),
        "R_region": float(R_region),
        "R_full": float(R_full),
        "R_per_residue": float(R_full / L) if L else np.nan,
        "R_region_per_residue": float(R_region / region_length) if region_length else np.nan,
        "R_pooled_full": R_pooled_full,
        "R_pooled_region": R_pooled_region,
        "R_full_lower_bound": float(R_region_obs),
        "R_full_upper_extreme": float(R_region_obs + (L - n_all) * (-np.log10(0.05))),
        "n_unmeasured_full": int(L - n_all),
        "n_unmeasured_region": int(region_length - n_region),
    }
    if not return_draws:
        return out

    rng = np.random.default_rng(seed)
    B = int(n_boot)
    q_draws = np.empty((B, N), dtype=float)
    complete = est["complete"]
    if complete.any():
        nn = np.broadcast_to(n[complete], (B, int(complete.sum())))
        pp = np.broadcast_to(s[complete] / np.maximum(n[complete], 1), (B, int(complete.sum())))
        q_draws[:, complete] = rng.binomial(nn.astype(int), pp) / n[complete]
    if (~complete).any():
        a, b = prior
        q_draws[:, ~complete] = rng.beta(
            s[~complete] + a,
            n[~complete] - s[~complete] + b,
            size=(B, int((~complete).sum())),
        )
    p_draws = (1.0 + 19.0 * q_draws) / 20.0
    r_draws = -np.log10(np.clip(p_draws, 1e-300, 1.0))

    r_reg = r_draws[:, in_region]
    R_region_draws = r_reg.sum(axis=1)
    gap_region = int(region_length - n_region)
    if gap_region > 0:
        idx = rng.integers(0, n_region, size=(B, gap_region))
        R_region_draws += np.take_along_axis(r_reg, idx, axis=1).sum(axis=1)

    gap_all = int(L - n_all)
    R_full_draws = r_draws.sum(axis=1)
    if gap_all > 0:
        idx = rng.integers(0, n_all, size=(B, gap_all))
        R_full_draws += np.take_along_axis(r_draws, idx, axis=1).sum(axis=1)

    p_mean_draws = p_draws.mean(axis=1)
    R_pooled_draws = -L * np.log10(np.clip(p_mean_draws, 1e-300, 1.0))

    out.update({
        "R_full_draws": R_full_draws,
        "R_region_draws": R_region_draws,
        "R_pooled_full_draws": R_pooled_draws,
        # Primary point estimates are posterior medians so that the point and
        # percentile interval describe the same posterior distribution of R.
        "R_full": float(np.median(R_full_draws)),
        "R_region": float(np.median(R_region_draws)),
        "R_per_residue": float(np.median(R_full_draws) / L) if L else np.nan,
        "R_region_per_residue": float(np.median(R_region_draws) / region_length) if region_length else np.nan,
        "R_full_mean": float(np.mean(R_full_draws)),
        "R_region_mean": float(np.mean(R_region_draws)),
        "R_pooled_full_median": float(np.median(R_pooled_draws)),
        "R_full_ci_lower": float(np.quantile(R_full_draws, 0.025)),
        "R_full_ci_upper": float(np.quantile(R_full_draws, 0.975)),
        "R_region_ci_lower": float(np.quantile(R_region_draws, 0.025)),
        "R_region_ci_upper": float(np.quantile(R_region_draws, 0.975)),
        "R_full_sd": float(np.std(R_full_draws, ddof=1)),
        "R_region_sd": float(np.std(R_region_draws, ddof=1)),
        "R_full_median": float(np.median(R_full_draws)),
    })
    return out


def threshold_position_counts(single_pos: np.ndarray, single_score: np.ndarray, single_y: np.ndarray, threshold: float, use_supplied_labels: bool):
    """Per-position functional counts at a score threshold.

    When *use_supplied_labels* is True, the supplied binary label is used (the
    primary ProteinGym criterion).  Otherwise functional is score > threshold.
    """
    single_pos = np.asarray(single_pos, int)
    single_score = np.asarray(single_score, float)
    single_y = np.asarray(single_y, int)
    if use_supplied_labels:
        y = single_y
    else:
        y = (single_score > threshold).astype(int)
    positions = np.unique(single_pos)
    if len(positions) == 0:
        return positions, np.array([], int), np.array([], int)
    n = np.bincount(single_pos, minlength=int(positions.max()) + 1)[positions]
    s = np.bincount(single_pos, weights=y, minlength=int(positions.max()) + 1)[positions]
    n = np.minimum(n, 19).astype(int)
    s = np.minimum(s, n).astype(int)
    return positions, n, s
