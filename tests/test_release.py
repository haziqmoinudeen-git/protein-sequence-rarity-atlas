import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from protein_rarity import estimate
from src.tolerance import fit_beta_binomial, position_counts, product_rarity, threshold_position_counts, tolerance_estimates
from scripts.verify_release import verify

ROOT = Path(__file__).resolve().parents[1]


def test_supplied_labels_and_strict_quantile():
    _, _, primary = threshold_position_counts([0, 0, 1], [.5, .7, .4], [1, 0, 1], .5, True)
    _, _, percentile = threshold_position_counts([0, 0, 1], [.5, .7, .4], [1, 0, 1], .5, False)
    np.testing.assert_array_equal(primary, [1, 1])
    np.testing.assert_array_equal(percentile, [1, 0])


def test_complete_and_partial_model():
    q = tolerance_estimates(np.array([19, 4]), np.array([9, 1]), (2, 3))
    assert q['q'][0] == pytest.approx(9/19)
    assert q['q'][1] == pytest.approx(3/9)
    first = product_rarity(np.array([19]), np.array([9]), [True], 1, 4, (1, 1))
    second = product_rarity(np.array([19]), np.array([9]), [True], 1, 4, (1, 1))
    np.testing.assert_array_equal(first['R_full_draws'], second['R_full_draws'])
    np.testing.assert_allclose(first['R_full_draws'], 4*first['R_region_draws'])


def test_custom_estimate_and_output(tmp_path):
    frame = estimate(ROOT/'examples/example_input.csv', ROOT/'examples/example_metadata.csv',
                     tmp_path, ('primary','q10','q25','q50','q75'))
    output = pd.read_csv(tmp_path/'assay_rarity.csv')
    pd.testing.assert_frame_equal(output, frame)
    assert list(output.definition) == ['primary','q10','q25','q50','q75']
    assert set(output.replicate_count) == {200}
    assert set(output.seed) == {20261111}
    positions, n, s, _ = position_counts(np.array([0,0,0,0,1,1,1,1]), np.array([1,0,1,0,1,0,0,1]))
    expected = product_rarity(n, s, positions < 2, 2, 4, fit_beta_binomial(s, n))
    assert output.iloc[0].R_full == pytest.approx(expected['R_full'])


def test_lookup_cli(tmp_path):
    result = subprocess.run([sys.executable, '-m', 'protein_rarity.cli', 'lookup',
                             '--atlas', str(ROOT/'data/atlas/protein_rarity_atlas.csv'),
                             '--uniprot', 'BLAT_ECOLX', '--format', 'json'],
                            check=True, text=True, capture_output=True, cwd=tmp_path)
    row, = json.loads(result.stdout)
    assert row['uniprot_id'] == 'BLAT_ECOLX' and row['R_full'] > 77


def test_published_release():
    verify()
