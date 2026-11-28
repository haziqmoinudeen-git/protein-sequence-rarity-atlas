# SPDX-License-Identifier: MIT
"""Check reported anchor values against the frozen tables."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def verify():
    def read(path):
        return pd.read_csv(ROOT/path)
    def rounded(values, expected, decimals):
        np.testing.assert_array_equal(np.round(np.array(values,dtype=float),decimals),expected)
    atlas=read('data/atlas/protein_rarity_atlas.csv')
    grouped=atlas.groupby('assay_type')
    labels=['Activity','Binding','Stability','Expression','Fitness']
    rounded(grouped.R_per_residue.median().loc[labels],[.311,.369,.311,.344,.381],3)
    threshold=read('manuscript_final/statistics/threshold_sensitivity.csv').query("category=='Overall'").set_index('threshold')
    rounded(threshold.loc[['q10','q25','primary','q50','q75'],'median_R'],[11.86,35.60,45.65,82.06,142.70],2)
    assays=read('data/figure_inputs/early/beta_lactamase_comparison.csv')
    rounded(sorted(assays.R_full),[106.27,108.24,120.37,125.61,128.41],2)
    corr=read('manuscript_final/statistics/length_correlations.csv').query("category=='Overall'").set_index('outcome')
    rounded(corr.loc[['R_full','R_per_residue'],'rho'],[.896,.147],3)
    multi=read('data/figure_inputs/figure_05/S13_Multisubstitution_overall.csv').query("scope=='All'").set_index('weighting')
    records=multi.loc['Variant records']
    proteins=multi.loc['Proteins']
    assert tuple(records[k] for k in ('n_assays','n_proteins','n'))==(67,66,1612330)
    rounded(100*np.array([records.observed,records.mean_predicted,proteins.observed,proteins.mean_predicted]),
            [60.79,70.63,27.08,25.87],2)
    rounded([proteins.signed_gap_pp,proteins.ci_lower,proteins.ci_upper],[-1.20,-4.66,2.40],2)
    gfp=read('data/figure_inputs/figure_05/S13_Multisubstitution_depth.csv').query("assay_id=='GFP_AEQVI_Sarkisyan_2016' and depth==10").iloc[0]
    assert gfp.n==299 and gfp.n_functional==1
    rounded([gfp.mean_predicted*100],[42.82],2)
    directional=read('data/figure_inputs/figure_05/Direction_depth_summary.csv')
    visible=directional.query("design=='design_aware' and minimum==100 and neutral_band==0.01 and cohort=='all' and metric=='marginal' and 3<=depth<=10")
    assert len(visible)==8 and (visible.restrictive>visible.compensatory).all()
    scaling=read('data/figure_inputs/figure_06/S16_Primary_Scaling.csv').query("cohort=='Natural primary'")
    assert ((scaling.lo>0)&(scaling.lo<=1)&(scaling.hi>=1)).all()
    screen=read('data/figure_inputs/comparative/exact_screen.csv.gz').query("cohort=='giant'")
    rounded([100*screen.null_relative.lt(0).mean(),-100*screen.null_relative.median()],[87.19,1.08],2)
    detailed=read('data/figure_inputs/comparative/render_detailed.csv')
    rounded(100*detailed.retained_fraction.agg(['median','min','max']),[81.96,24.05,100],2)
    benchmark=read('data/benchmarks/holdout_results.csv')
    assert benchmark.key.nunique()==1050 and benchmark.condition.nunique()==35
    pairs=benchmark.query("policy=='Near-null' and n_truth_pairs>0")
    old=pairs.query("method=='Archived'").set_index('key')
    new=pairs.query("method=='Exact + seed'").set_index('key').loc[old.index]
    assert len(old)==840
    for target,row in [([702,594,420],old),([777,712,698],new)]:
        assert (row[['discovered_pairs','passed_pairs','assigned_pairs']].gt(0).sum()==target).all()
    rounded([100*old.correct_credits.sum()/old.truth_credits.sum(),100*new.correct_credits.sum()/new.truth_credits.sum(),
             100*old.correct_credits.sum()/old.credited.sum(),100*new.correct_credits.sum()/new.credited.sum()],
            [62.23,83.75,62.58,72.44],2)
    models=read('data/figure_inputs/comparative/assembly_length_models.csv').query("model=='power'").set_index('response')
    rounded(models.loc[['operations','null_median'],'beta'],[.839,.883],3)
    phase=read('data/figure_inputs/architecture/final8_phase_statistics.csv').query(
        "gene=='TTN' and mode=='within-copy family' and metric=='identity × coverage'").iloc[0]
    rounded([phase['within'],phase['between']],[.571,.366],3)
    np.testing.assert_allclose(phase.p_upper,1/2001)
    motifs=read('data/benchmarks/motif_paired_summary.csv')
    assert motifs.query("condition=='negative-motif' and metric=='credit_fraction'").iloc[0].five<.033
    positive=motifs.query("metric=='assigned' and not condition.str.startswith('negative')",engine='python')
    assert len(positive)==5 and positive['n'].sum()==100 and positive.difference.eq(0).all()
    print('Verified phenotype, thresholds, multisubstitution, scaling, assembly, catalogue and validation anchors.')


if __name__=='__main__':
    verify()
