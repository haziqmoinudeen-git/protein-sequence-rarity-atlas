from collections import Counter
import math

import numpy as np
import pandas as pd
import pytest

from protein_rarity import estimate_rarity
from protein_rarity.assembly import constructive_complexity
from protein_rarity.multisubstitution import classify, retention_by_depth
from protein_rarity.projection import density_expression, stability_projection
from protein_rarity.sequence_space import hamming_ball, hamming_shell


@pytest.mark.parametrize('seq', ['A','ACDEFG','ACACACAC','AAAAAAA','ACDEACDEDDD'])
def test_constructive_bounds(seq):
    answer = constructive_complexity(seq)
    assert answer.reconstruct()==seq
    assert answer.lower_bound<=answer.upper_bound<=len(seq)-1
    assert answer==constructive_complexity(seq)


def test_complete_sites_and_invalid_record():
    alternatives = 'CDEFGHIKLMNPQRSTVWY'
    df = pd.DataFrame({'mutant':['A1'+a for a in alternatives], 'functional':0})
    out = estimate_rarity(df,'AA',replicates=16)
    assert out['sites']['p'][0]==pytest.approx(.05)
    assert out['rarity']==pytest.approx(2*math.log10(20))
    assert out['confidence_interval']==estimate_rarity(df,'AA',replicates=16)['confidence_interval']
    df.loc[0,'mutant']='C1D'
    with pytest.raises(ValueError):
        estimate_rarity(df,'AA')


def test_multisubstitution_duplicates_and_neutral_edges():
    df = pd.DataFrame({'mutant':['A1C:C2D']*2, 'functional':[1,0]})
    rows = retention_by_depth(df,'AC',np.array([0.,1.]))
    assert tuple(rows.iloc[0].iloc[:4])==pytest.approx((2,2,.5,.05))
    d = pd.DataFrame({'lower':[-.01,.02,-.1,0.8], 'upper':[.01,.09,-.02,np.inf]})
    assert list(classify(d,.01).category)==['neutral','restrictive','compensatory','restrictive']


def test_projection_remains_logarithmic():
    answer = stability_projection(26569)
    assert answer['log10_density']==pytest.approx(-7773.013997935732)
    assert answer['extrapolated']
    assert density_expression(7773.01)=='10^(-7773.01)'
    assert hamming_shell(400,300)>10**400
    assert hamming_ball(10,2)==1+10*19+45*19**2


def test_cluster_weighted_fit():
    pytest.importorskip('statsmodels')
    from protein_rarity.scaling import fit
    sizes=np.arange(30,78,3)
    rows=pd.DataFrame({'length_region':sizes,'R_region':.2*sizes**1.25,
                       'protein_id':[str(j) for j in range(len(sizes))]})
    model,draws,_=fit(rows,'synthetic','stability')
    assert model['beta']==pytest.approx(1.25)
    assert np.allclose(draws[0],1.25)


def test_five_null_catalogue():
    pytest.importorskip('parasail')
    pytest.importorskip('pydivsufsort')
    from protein_rarity._repeat_calibration import repeated_mask,shuffle_around,stable_rng,shuffled
    from protein_rarity.reuse import analyse_reuse
    seq='ACDEFGHIKLMNPQRSTVWY'*4
    mask = repeated_mask(seq)
    nul = shuffle_around(seq,mask,stable_rng(seq,'test'))
    assert Counter(nul)==Counter(seq)
    assert all(a==b for a,b,keep in zip(seq,nul,mask) if keep)
    control=shuffled(seq,stable_rng(seq,'test'),'dipeptide')
    assert Counter(zip(seq,seq[1:]))==Counter(zip(control,control[1:]))
    answer=analyse_reuse(seq,'composition-aware',representative=False)
    coordinates=answer['coordinates']
    assert len(answer['null_maxima'])==5 and all(len(x)==19 for x in answer['null_maxima'].values())
    assert answer['reconstruction_verified']
    assert answer['canonical_length']==answer['effective']+answer['credited']
    assert all(first['end']<=last['start'] for first,last in zip(coordinates,coordinates[1:]))
    assert answer['credited']>0


def test_annotation_reuse_sensitivity():
    pytest.importorskip('Bio')
    from protein_rarity.architecture import annotation_catalogue, superrepeats
    a,b='ACDEFGHIKLMN','PQRSTVWYACDE'
    seq=a+b+a+b
    records=[dict(id=f'm{i}',start=12*i,end=12*(i+1),sequence=s,family=f,topology=f)
             for i,(s,f) in enumerate([(a,'A'),(b,'B'),(a,'A'),(b,'B')])]
    assert superrepeats(records)[0]['copies']==2
    result=annotation_catalogue(seq,pd.DataFrame(records))
    assert result['effective']==24 and result['reconstruction_verified']
