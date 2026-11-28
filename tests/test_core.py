"""Fast, data-independent tests for the core statistical machinery.

These tests deliberately use small synthetic inputs so they run in a few seconds
and can be executed by the Phase 5 acceptance check without re-reading the
ProteinGym archives.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from src.config import AA, AA_INDEX, N_BOOT, SEED, THRESHOLDS
from src.decay import (
    bootstrap_decay,
    cv_nll,
    decay_logp,
    equivalent_tolerance,
    fit_all_models,
    fit_decay,
    global_log_probability,
    global_rarity,
    hamming_log_weights,
    hamming_normalisation,
)
from src.parsing import (
    MutationError,
    load_parsed,
    parse_mutation_string,
    parse_region,
    save_parsed,
)
from src.tolerance import (
    fit_beta_binomial,
    position_counts,
    product_rarity,
    threshold_position_counts,
    tolerance_estimates,
)
from src.utils import md_table
from src.validation import _metrics, _safe_auc


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

REF = "ACDEFGHIKLMNPQRSTVWY" * 2  # 40 residues


def test_parse_single_and_multi_mutation():
    out = parse_mutation_string("A1C", REF)
    assert out == ((0, "A", "C"),)
    out = parse_mutation_string("A1C:D3E", REF)
    assert out == ((0, "A", "C"), (2, "D", "E"))


@pytest.mark.parametrize("bad", ["", "A1", "1C", "A1C:", "a1c", "A0C", "A41C", "Z1C"])
def test_parse_malformed(bad):
    with pytest.raises(MutationError):
        parse_mutation_string(bad, REF)


def test_parse_reference_mismatch_and_repeat():
    with pytest.raises(MutationError):
        parse_mutation_string("C1A", REF)
    with pytest.raises(MutationError):
        parse_mutation_string("A1C:A1D", REF)


def test_parse_synonymous_only_rejected():
    with pytest.raises(MutationError):
        parse_mutation_string("A1A", REF)


def test_parse_region_metadata_and_expansion():
    r = parse_region("5-20", len(REF))
    assert r == {"region_start": 5, "region_end": 20, "region_length": 16, "region_expanded": False}
    # Observed positions are zero-based; 0 -> residue 1, 30 -> residue 31.
    r = parse_region("5-20", len(REF), np.array([0, 30]))
    assert (r["region_start"], r["region_end"], r["region_expanded"]) == (1, 31, True)
    # Malformed metadata falls back to the full sequence.
    r = parse_region("bad", len(REF))
    assert (r["region_start"], r["region_end"], r["region_length"]) == (1, len(REF), len(REF))


def test_save_load_parsed_roundtrip(tmp_path):
    parsed = {
        "DMS_id": "synthetic",
        "ref_length": 3,
        "single_pos": np.array([0, 1, 2], dtype=np.int32),
        "single_y": np.array([1, 0, 1], dtype=np.int8),
        "depth_n": {1: 10, 2: 4},
        "note": "ok",
    }
    p = tmp_path / "x.npz"
    save_parsed(parsed, p)
    loaded = load_parsed(p)
    assert loaded["DMS_id"] == "synthetic"
    # JSON object keys are strings; downstream code coerces with int().
    assert {int(k): v for k, v in loaded["depth_n"].items()} == {1: 10, 2: 4}
    np.testing.assert_array_equal(loaded["single_pos"], parsed["single_pos"])
    np.testing.assert_array_equal(loaded["single_y"], parsed["single_y"])


# ---------------------------------------------------------------------------
# Position tolerance
# ---------------------------------------------------------------------------

def test_position_counts_aggregate_and_cap():
    pos = np.array([0, 0, 0, 1, 1])
    y = np.array([1, 1, 0, 1, 0])
    p, n, s, complete = position_counts(pos, y)
    np.testing.assert_array_equal(p, [0, 1])
    np.testing.assert_array_equal(n, [3, 2])
    np.testing.assert_array_equal(s, [2, 1])
    assert not complete.any()


def test_tolerance_estimates_complete_math():
    n = np.array([19, 19])
    s = np.array([19, 0])
    est = tolerance_estimates(n, s, (1.0, 1.0))
    np.testing.assert_allclose(est["q"], [1.0, 0.0])
    np.testing.assert_allclose(est["p"], [1.0, 0.05])
    np.testing.assert_allclose(est["r"], [0.0, -math.log10(0.05)])
    assert est["complete"].all()
    np.testing.assert_allclose(est["k_alphabet"], [20.0, 1.0])


def test_tolerance_estimates_partial_pools_towards_prior():
    n = np.array([19, 2])
    s = np.array([19, 2])
    est = tolerance_estimates(n, s, (2.0, 2.0))
    assert est["q"][0] == 1.0
    assert 0.5 < est["q"][1] < 1.0
    assert est["q_lower"][1] <= est["q"][1] <= est["q_upper"][1]


def test_beta_binomial_complete_returns_uninformative_prior():
    a, b = fit_beta_binomial(np.array([19, 19]), np.array([19, 19]))
    assert (a, b) == (1.0, 1.0)


def test_beta_binomial_partial_is_positive_and_reproducible():
    s = np.array([1, 5, 2, 8])
    n = np.array([3, 9, 4, 12])
    a1, b1 = fit_beta_binomial(s, n)
    a2, b2 = fit_beta_binomial(s, n)
    assert a1 == a2 and b1 == b2
    assert a1 > 0 and b1 > 0
    assert math.isfinite(a1) and math.isfinite(b1)


# ---------------------------------------------------------------------------
# Product rarity and bootstrap uncertainty
# ---------------------------------------------------------------------------

def test_product_rarity_all_functional_is_zero():
    out = product_rarity(
        n=np.array([19, 19]), s=np.array([19, 19]),
        in_region=np.array([True, True]), region_length=2, L=2,
        prior=(1.0, 1.0), n_boot=20, seed=SEED,
    )
    assert out is not None
    assert abs(out["R_full"]) < 1e-12
    assert abs(out["R_region"]) < 1e-12
    assert out["R_per_residue"] == 0.0


def test_product_rarity_all_nonfunctional_and_gap_imputation():
    # Two measured positions, both with zero functional alternatives: p=0.05.
    r = -math.log10(0.05)
    out = product_rarity(
        n=np.array([19, 19]), s=np.array([0, 0]),
        in_region=np.array([True, True]), region_length=2, L=4,
        prior=(1.0, 1.0), n_boot=50, seed=7,
    )
    assert abs(out["R_full_plugin"] - 4 * r) < 1e-9
    assert abs(out["R_region_plugin"] - 2 * r) < 1e-9
    assert abs(out["R_region"] - 2 * r) < 1e-6
    assert abs(out["R_full"] - 4 * r) < 1e-6
    assert out["R_full_ci_lower"] <= out["R_full"] <= out["R_full_ci_upper"]
    assert out["R_full_draws"].shape == (50,)


def test_product_exceeds_pooled_for_heterogeneous_positions():
    n = np.array([19, 19, 19])
    s = np.array([19, 19, 0])
    out = product_rarity(
        n=n, s=s, in_region=np.ones(3, bool), region_length=3, L=3,
        prior=(1.0, 1.0), n_boot=20, seed=1,
    )
    assert out["R_full_plugin"] > out["R_pooled_full"]


def test_product_alphabet_equivalence():
    n = np.array([19, 19, 19, 10])
    s = np.array([19, 0, 7, 4])
    est = tolerance_estimates(n, s, (1.0, 1.0))
    r_from_alphabet = np.log10(20.0 / est["k_alphabet"])
    np.testing.assert_allclose(est["r"], r_from_alphabet, atol=1e-12)


def test_product_deterministic_seed():
    kwargs = dict(
        n=np.array([19, 19]), s=np.array([10, 4]),
        in_region=np.array([True, True]), region_length=2, L=3,
        prior=(1.0, 1.0), n_boot=30,
    )
    a = product_rarity(seed=123, **kwargs)
    b = product_rarity(seed=123, **kwargs)
    np.testing.assert_array_equal(a["R_full_draws"], b["R_full_draws"])


def test_threshold_position_counts_supplied_and_score():
    pos = np.array([0, 0, 1, 1])
    score = np.array([1.0, 2.0, 3.0, 4.0])
    y = np.array([0, 1, 1, 1])
    p, n, s = threshold_position_counts(pos, score, y, threshold=0, use_supplied_labels=True)
    np.testing.assert_array_equal(p, [0, 1])
    np.testing.assert_array_equal(n, [2, 2])
    np.testing.assert_array_equal(s, [1, 2])
    _, _, s2 = threshold_position_counts(pos, score, y, threshold=2.5, use_supplied_labels=False)
    np.testing.assert_array_equal(s2, [0, 2])


# ---------------------------------------------------------------------------
# Decay models and Hamming integration
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("L", [1, 5, 50, 200])
def test_hamming_weights_normalise(L):
    assert abs(hamming_normalisation(L) - 1.0) < 1e-9
    assert len(hamming_log_weights(L)) == L + 1


def test_decay_logp_forms():
    d = np.array([1.0, 2.0, 3.0])
    np.testing.assert_allclose(decay_logp("exponential", [0.5], d), -0.5 * d)
    np.testing.assert_allclose(decay_logp("stretched", [0.5, 1.5], d), -0.5 * d ** 1.5)
    np.testing.assert_allclose(decay_logp("quadratic", [0.1, 0.01], d), -0.1 * d - 0.01 * d * d)
    with pytest.raises(ValueError):
        decay_logp("nope", [1.0], d)


def test_constant_retention_global_rarity_is_zero():
    assert abs(global_log_probability("exponential", [0.0], 100)) < 1e-12
    assert abs(global_rarity("exponential", [0.0], 100)) < 1e-9
    assert abs(equivalent_tolerance("exponential", [0.0], 100) - 1.0) < 1e-12


def test_global_rarity_increases_with_decay_and_length():
    assert global_rarity("exponential", [0.01], 150) < global_rarity("exponential", [0.05], 150)
    assert global_rarity("exponential", [0.05], 50) < global_rarity("exponential", [0.05], 150)


def test_fit_decay_recovers_synthetic_exponential():
    # Retention 0.8 per mutation: k/n = 0.8^d.
    d = np.arange(1, 7)
    n = np.full(len(d), 20000.0)
    k = np.round(n * 0.8 ** d)
    fit = fit_decay("exponential", d, k, n)
    assert fit is not None
    assert fit["theta"][0] == pytest.approx(-math.log(0.8), rel=0.02)
    assert fit["converged"]


def test_fit_all_models_two_depths_uses_aicc():
    fits, primary, cv = fit_all_models({1: 1000, 2: 1000}, {1: 800, 2: 650}, min_n=10)
    assert len(fits) == 1
    assert primary is not None and primary["model"] == "exponential"
    assert primary["selection"] == "aicc"
    assert cv == {}


def test_fit_all_models_three_depths_uses_cv():
    depth_n = {1: 2000, 2: 2000, 3: 2000}
    depth_k = {1: 1600, 2: 1300, 3: 1050}
    fits, primary, cv = fit_all_models(depth_n, depth_k, min_n=10)
    assert len(fits) == 3
    assert primary is not None
    assert primary["selection"] == "leave-one-depth-out"
    assert set(cv) == {"exponential", "stretched", "quadratic"}
    assert cv_nll("exponential", [1, 2, 3], [1600, 1300, 1050], [2000] * 3) is not None


def test_bootstrap_decay_shape():
    out = bootstrap_decay("exponential", [0.2], [1, 2, 3], [800, 640, 512], [1000] * 3,
                          L=20, n_boot=5, seed=4)
    assert out["draws"].shape == (5,)
    assert out["n_boot"] == 5
    assert out["n_success"] <= 5


# ---------------------------------------------------------------------------
# Validation metrics and formatting
# ---------------------------------------------------------------------------

def test_metrics_perfect_and_single_class():
    y = np.array([0, 0, 1, 1])
    p = np.array([0.1, 0.2, 0.8, 0.9])
    m = _metrics(y, p)
    assert m["auc"] == 1.0
    assert m["n"] == 4
    assert m["observed"] == 0.5
    assert m["brier_skill"] > 0
    assert math.isnan(_safe_auc(np.array([1, 1, 1]), np.array([0.2, 0.5, 0.8])))


def test_metrics_baseline_override():
    y = np.array([0, 1, 0, 1])
    p = np.full(4, 0.5)
    m = _metrics(y, p, baseline=0.5)
    assert m["brier"] == pytest.approx(0.25)
    assert m["brier_skill"] == pytest.approx(0.0)


def test_md_table_renders_and_truncates():
    df = pd.DataFrame({"a": [1.0, 2.0], "b": ["x", "y"]})
    text = md_table(df, max_rows=1)
    assert "| a | b |" in text
    assert "Showing 1 of 2 rows" in text


def test_config_contract():
    assert len(AA) == 20
    assert len(AA_INDEX) == 20
    assert N_BOOT == 200
    assert [t[0] for t in THRESHOLDS] == ["primary", "q10", "q25", "q50", "q75"]
    assert isinstance(SEED, int)
