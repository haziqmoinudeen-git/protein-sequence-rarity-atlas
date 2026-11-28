from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from analyse_quantitative_epistasis import classify, expected_score, depth_comparisons, verify_s13


def test_expected_score_log_and_background_null():
    a,b,wt = np.log10([20,30,100])
    np.testing.assert_allclose(10**expected_score(a,b,wt,10),6)
    np.testing.assert_allclose(10**expected_score(a,b,wt,10,10),10+10*20/90)


def test_threshold_partition_distinguishes_null_and_ambiguous():
    actual = np.array([0,0,1,1,0,1])
    both = np.array([True,True,False,False,True,True])
    predicted = np.array([.3,.7,.7,.3,.51,.7])
    observed = np.array([.2,.2,.8,.8,.1,.8])
    assert classify(actual,both,predicted,observed,.5,.02,np.zeros(6,bool)).tolist() == [
        'Expected cumulative loss','Additional restrictive departure','Expected retention',
        'Additional enhancing departure','Ambiguous','Binary agreement']


def test_fixed_cohort_keeps_identical_assay_sets():
    rows = []
    for ident,last in [('a',5),('b',4)]:
        for depth in range(2,last+1):
            rows.append(dict(assay_id=ident,uniprot_id=ident,assay_category='Activity',depth=depth,
                             n=100,signed_gap_pp=depth,observed=.2,mean_predicted=.2+depth/100))
    estimates,changes = depth_comparisons(pd.DataFrame(rows))
    sample=estimates.query('scope == "All" and depth_to == 5 and minimum_records == 100')
    assert sample.n_assays.eq(1).all()
    assert changes.query('scope == "All" and depth_to == 5').change_pp.eq(3).all()


def test_s14_counts_reconcile_with_s13():
    verify_s13()
    sup=ROOT/'manuscript_final/supplementary'
    binary=pd.read_csv(sup/'S14_Quantitative_epistasis_binary.csv')
    assert binary[['n','losses','retentions']].sum().tolist()==[816930,66675,22532]
    p=pd.read_csv(sup/'S14_Quantitative_epistasis_threshold_crossing.csv')
    keys=['assay_id','null_model','margin_score','uncertainty_rule','both_singles_pass']
    total=p.groupby(keys).agg(expected=('n_discordant','first'),count=('n','sum'))
    assert total.expected.eq(total['count']).all()
