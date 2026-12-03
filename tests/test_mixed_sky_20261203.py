from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
for folder in ('scripts','scripts/physical_priors_20261202','scripts/gaia_only_comparison_20261203','scripts/mixed_sky_20261203'):
    sys.path.insert(0,str(ROOT/folder))
from mixed_common import omega
from sky_model import DirectionForest
from photdis.baseline_v0 import HistogramQRF
from photdis.unified_qrf import forecast

def test_direction_vectors_cross_seam_and_preserve_exact_poles():
    l=np.array([0.,27.,359.9,0.1,37.,-72.])
    b=np.array([37.,-90.,10.,10.,90.,90.])
    a=omega(l,b)
    np.testing.assert_allclose(a,omega(l+360,b),atol=2e-15)
    np.testing.assert_allclose(np.linalg.norm(a,axis=1),1.)
    np.testing.assert_array_equal(a[-2:],[[0.,0.,1.],[0.,0.,1.]])
    assert np.linalg.norm(a[2]-a[3])<.004

def test_direction_draws_use_the_parent_support_and_same_static_rows():
    rng=np.random.default_rng(4403);m=rng.normal(17.,.6,(250,3))
    vec=omega(rng.uniform(0,360,250),rng.uniform(-70,70,250))
    y=5.+m[:,0]-m[:,1]+4*vec[:,2];labels=np.full(len(m),-1)
    kw=dict(feature_schema='CM',n_estimators=4,min_samples_leaf=3,max_features=1,seed=184)
    parent=HistogramQRF(3,**kw).fit(m,y,labels)
    sky=DirectionForest(3,**kw).fit(np.c_[m,vec],y,labels,fit_support=False)
    selected=np.array([9,37,212])
    f=10**((22.5-m[selected])/2.5);f[1]*=1e5
    args=(f,np.ones_like(f)*1e7,np.ones_like(f),selected,np.zeros(3,bool),np.zeros((3,2)),np.zeros((3,3)),np.zeros((6,6)))
    a=forecast(parent,*args,draws=4)
    b=forecast(sky,*args,draws=4,fixed_features=vec[selected],support_model=parent)
    np.testing.assert_array_equal(a['rows'],b['rows'])
    assert 1 not in b['rows'] and len(b['rows'])>0
    for j,i in enumerate(b['rows']):
        z=forecast(sky,*(arg[i:i+1] if k<5 else arg for k,arg in enumerate(args)),draws=4,fixed_features=vec[selected[i:i+1]],support_model=parent)
        np.testing.assert_allclose(b['mass'][j],z['mass'][0],atol=2e-6)
