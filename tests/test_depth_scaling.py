from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from analyse_depth_scaling import coverage, cross_entropy, fit


def test_generalised_fit_recovers_curvature():
    k=np.arange(2.,9.)
    y=np.exp(-.025*k**1.8)
    coef,shape,p,bound=fit('Generalised exponential',k,y,np.ones(len(k)),
                           np.ones(len(k)),np.ones(len(k),bool))
    np.testing.assert_allclose([coef[0],shape],[.025,1.8],rtol=1e-3)
    np.testing.assert_allclose(p,y,atol=1e-5)
    assert not bound


def test_signed_offset_is_a_valid_probability():
    k=np.arange(2.,9.)
    baseline=np.exp(-.2*k)
    y=baseline*np.exp(.07*k)
    coef,_,pred,_=fit('Linear',k,y,np.ones(len(k)),baseline,np.ones(len(k),bool))
    np.testing.assert_allclose(coef,[-.07],atol=1e-6)
    np.testing.assert_allclose(pred,y,atol=1e-6)
    assert np.all((pred>=0)&(pred<=1))
    assert np.isfinite(cross_entropy(0.,0.))


def test_coverage_preserves_real_zero_counts():
    d=pd.DataFrame(dict(assay_id=['a','a','b'],uniprot_id=['X','X','Y'],depth=[2,3,2],
                        n=[500,25,3],observed=[.5,0.,1.],mean_predicted=[.5,.25,.75]))
    cells,c=coverage(d)
    assert len(cells)==3 and np.isnan(cells.additional_R.iloc[1])
    assert c.query('minimum_records==25 and minimum_depths==2').n_assays.item()==1


def test_public_atlas_preserves_all_s13_cells_and_primary_models():
    directory=ROOT/'manuscript_final/supplementary'
    d=pd.read_csv(directory/'S13_Multisubstitution_depth.csv')
    s=pd.read_csv(directory/'S15_Depth_scaling_coverage.csv')
    pd.testing.assert_frame_equal(s[d.columns],d)
    assert s.assay_id.nunique()==67 and s.uniprot_id.nunique()==66
    fits=pd.read_csv(directory/'S15_Depth_scaling_fits.csv').query("fit_scope=='Primary'")
    p=pd.read_csv(directory/'S15_Depth_scaling_curves.csv')
    assert fits.assay_id.nunique()==8 and fits.n_depths.min()==6
    assert p.fitted_fraction.between(0,1).all()
    assert np.isfinite(p.cv_excess_loss).all()
