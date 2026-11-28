from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from analyse_multisubstitution import paired_depths, parse_variant, report_rates, sign_p


def test_variant_parser_validates_reference_and_collapses_token_order():
    expected = ((0, 'G'), (2, 'A'))
    assert parse_variant('D3A:A1G', 'ACD') == expected
    for invalid in ['A1G:A1V', 'V1G:D3A', 'A0G:D3A', 'A1A:D3A', 'A1G:D3?']:
        assert parse_variant(invalid, 'ACD') == ()


def test_gap_and_ratio():
    assert report_rates(10,.25,.5)['signed_gap_pp'] == 25
    assert report_rates(10,.5,.25)['absolute_gap_pp'] == 25
    assert np.isnan(report_rates(10,0,.2)['predicted_to_observed'])
    assert sign_p(pd.Series([-1,0,1])) == 1


def test_depth_matching_requires_consecutive_adequately_sampled_cells():
    d = pd.DataFrame(dict(assay_id=['a','a','a','b','b'],uniprot_id=['x']*5,
                          assay_category=['Activity']*5,depth=[2,3,4,2,4],
                          signed_gap_pp=[2,7,9,8,10],n=[100,200,99,150,150]))
    rows = paired_depths(d,100)
    assert rows[['assay_id','depth_from','depth_to','change_pp']].values.tolist() == [['a',2,3,5]]


def test_release_s13_reconciles_s12_and_joint_counts():
    directory = ROOT/'manuscript_final/supplementary'
    depth = pd.read_csv(directory/'S13_Multisubstitution_depth.csv')
    legacy = pd.read_csv(directory/'S12_Multimutant_validation_depth.csv')
    keys = ['assay_id','depth']
    merged = depth.merge(legacy,on=keys,validate='one_to_one',suffixes=('', '_s12'))
    assert len(depth) == len(legacy) == len(merged)
    for key in ['n','observed','mean_predicted']:
        np.testing.assert_allclose(merged[key],merged[key+'_s12'])
    assert depth.n.sum() == 1612330
    assert depth.n_unique_sequences.le(depth.n).all()
    assert depth.n_all_singles_measured.le(depth.n).all()
    doubles = pd.read_csv(directory/'S13_Multisubstitution_doubles.csv')
    expected = depth.query('depth == 2').set_index('assay_id').n_all_singles_measured
    pd.testing.assert_series_equal(doubles.groupby('assay_id').n.sum(),
                                   expected.sort_index().rename('n'))
    grouped = doubles.groupby(['assay_id','passing_singles']).conditional_fraction.sum()
    denominators = doubles.groupby(["assay_id", "passing_singles"]).n.sum()
    np.testing.assert_allclose(grouped, denominators.gt(0).astype(int))
