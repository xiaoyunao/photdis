import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/"scripts"),str(ROOT/"publication_closeout_unified")]

from photdis.baseline_v0 import ADVISOR_FEATURES, HistogramQRF
from photdis.unified_qrf import forecast, formal_error_features
from photdis_advisor_models import inputs, training_draw
from photdis_advisor_roster import quality
from photdis_advisor_statistics import normal_log_score, spatial_density, spatial_pdf
from photdis_final_v2_systems import hugs_member_mask
from photdis_publication_hsc import compare
from photdis.v3.metrics import histogram_reference_score
from read_source import read_source


def test_hugs_membership_percent_and_original_faint_ids():
    p = [-1,np.nan,0,.9,90,90.1,99.999,100,100.1]
    np.testing.assert_array_equal(hugs_member_mask(p),[False,False,False,False,False,True,True,True,False])
    store=ROOT/"manifests/publication_closeout_20261201/hugs"
    with (store/"anchor_original_faint29.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==29
    assert all(r["change"]=="retained" and r["old_actual_fit"]=="False" and r["new_actual_fit"]=="False" for r in rows)
    assert len({int(r["ls_id"]) for r in rows})==29
    assert sum(r["new_role"]=="2" for r in rows)==13
    assert sum(r["new_role"]=="1" for r in rows)==16


def test_explicit_model_inputs_and_reported_mag_errors():
    m=np.array([[18.,17.,15.]])
    t=dict(flux=np.array([[10.,5.,2.]]),flux_ivar=np.array([[1.,4.,25.]]),
           wise_flux=np.array([[100.,10.]]),wise_flux_ivar=np.ones((1,2)),wise_mw_transmission=np.array([[.8,1.]]))
    for k,v in {"M":[18.],"C":[1.,2.],"CM":[1.,2.,18.]}.items():
        model=HistogramQRF(len(ADVISOR_FEATURES[k]),feature_schema=k,max_features=1)
        np.testing.assert_allclose(model.feature_matrix(inputs(k,m,t))[0],v)
        assert type(model.forest.max_features) is int
    model=HistogramQRF(6,feature_schema="CME",max_features=1)
    np.testing.assert_allclose(model.feature_matrix(inputs("CME",m,t)), [[1,2,18,*formal_error_features(t["flux"],t["flux_ivar"])[0]]])
    wise=22.5-2.5*np.log10(np.array([100/.8,10]))
    model=HistogramQRF(4,feature_schema="C12",max_features=1)
    np.testing.assert_allclose(model.feature_matrix(inputs("C12",m,t)),[[1,2,15-wise[0],wise[0]-wise[1]]])


def test_application_same_flux_draw_for_g_and_mu_with_existing_forest(monkeypatch):
    monkeypatch.setattr("photdis.unified_qrf.support", lambda model, mags: np.zeros(len(mags),bool))
    class Echo:
        feature_schema="M"
        edges=np.arange(0.,41.)
        centers=edges[:-1]+.5
        def feature_matrix(self,x):
            return x[:,:1]
        def distribution(self,x):
            # Put M_g in its bin. The median mu stays within a bin of zero.
            mass=np.zeros((len(x),len(self.centers)))
            mass[np.arange(len(x)),np.floor(x[:,0]).astype(int)]=1
            return mass,None
    flux=np.array([[39.8107,70.,120.]])
    t=np.ones_like(flux)
    ivar=np.ones_like(flux)*.1
    args=(flux,ivar,t,np.array([12],"i8"),np.array([False]),np.zeros((3,2)),np.zeros((3,3)),np.zeros((6,6)))
    z=forecast(Echo(),*args,draws=16,diagnostic=True)
    assert abs(z["mu"][0,2])<.51 and not z["supported"][0]
    np.testing.assert_allclose(z["mass"].sum(axis=1),1)
    old=HistogramQRF(2)
    del old.feature_schema
    np.testing.assert_array_equal(old.feature_matrix(np.array([[4.,3.,1.]])),[[1,2]])


def test_training_noise_and_signed_reference_convolution():
    t=dict(identity=np.array([9,13],"i8"),flux=np.full((2,3),30.),flux_ivar=np.ones((2,3)),mw_transmission=np.ones((2,3)),
           north=np.array([True,False]),label_mu=np.array([10.,11.]),label_sigma_mu=np.array([.05,.1]),
           chosen=np.array([0,1]),gaia_parallax_corrected=np.array([1.,np.nan]),gaia_parallax_error=np.array([.02,np.nan]))
    transform=(np.zeros((3,2)),np.eye(3)*.01,np.eye(6))
    a,mu,_=training_draw(t,1,transform)
    b,truth,_=training_draw(t,1,transform)
    np.testing.assert_array_equal(a,b)
    np.testing.assert_array_equal(mu,truth)
    assert abs(mu[0]-10)<.2
    edges=np.repeat(np.arange(7.,18.)[None,:],2,axis=0)
    mass=np.repeat(np.full((1,10),.1),2,axis=0)
    center=np.array([9.3,18.5])
    error=np.array([.06,.12])
    want=[histogram_reference_score(edges[i],mass[i],center[i],error[i]) for i in range(2)]
    np.testing.assert_allclose(normal_log_score(edges,mass,center,error),want)


def test_wise_flags_and_hsc_pairing():
    ones=np.ones(6)
    q=quality(np.array([5.,5.,5.,5.,4.99,5.]),ones,np.array([1.,1.01,1,1,1,1]),
              np.array([1,1,1,0,1,1]),np.array([0,0,1,0,0,0]),np.array([0,0,0,0,0,1]))
    np.testing.assert_array_equal(q,[True,False,False,False,False,False])
    blocks=np.repeat(np.arange(12),2)
    a=np.arange(24.)*.01
    result,_=compare(blocks,a,a+.02)
    np.testing.assert_allclose([result[k] for k in ("gain","low95","high95","loo_min","loo_max")],.02)
    assert result["grade"]=="positive"


def test_spatial_prior_integrates_d_cubed_and_preserves_zero_mass():
    source=dict(row=np.array([0]),mass=np.array([[.4,0.,.6,0.]],"f4"),
                mu_edges=np.round(np.linspace(12,12.4,5)[None,:],5),supported=np.ones(1,bool))
    t=dict(l=np.array([90.]),b=np.array([30.]))
    z,checks=spatial_pdf(source,t,"D")
    assert np.all(z["mass"][source["mass"]==0]==0)
    np.testing.assert_allclose(z["mass"].sum(dtype="f8"),1,atol=1e-7)
    assert 0<checks["effective_fraction"][0]<=1
    left,right=source["mu_edges"][0,:2]
    mu=np.linspace(left,right,2049)
    d=10**((mu-10)/5)
    R=np.hypot(8,d*np.cos(np.pi/6))
    h=np.abs(d*.5+.025)
    disk=np.exp(-(R-8)/2.6-h/.3)+.12*np.exp(-(R-8)/3.6-h/.9)
    want=np.trapz(disk*d**3,mu)/(right-left)
    pred=np.exp(spatial_density(source["mu_edges"],t["l"],t["b"],"D"))[0,0]
    np.testing.assert_allclose(pred,want,rtol=1e-7)


def test_publication_fixture_current_states():
    fixture=ROOT/"publication_closeout_unified"
    import json
    readbacks=json.loads((fixture/"example_readback.json").read_text())
    assert len(readbacks)==34 and {r["state"] for r in readbacks}=={0,1,2}
    for row in readbacks:
        actual=read_source(fixture/"example",row["partition"],int(row["ls_id"]),(5.,10.))
        if actual["state"]:
            for key in ("window_probability","layer_probabilities","distance_quantiles_kpc","layer_error","quantile_error_mag"):
                np.testing.assert_allclose(actual.pop(key),row.pop(key),rtol=0,atol=1e-13)
        assert actual==row


def test_paired_global_equal_cell_score_and_distance_guard():
    from photdis_advisor_statistics import field_tables
    from unified_sample_training_pool import CHANNELS
    sizes=[48,36]
    n=sum(sizes)
    w=np.r_[np.ones(sizes[0]),np.full(sizes[1],3.)]
    p=dict(weight=w,sky_block=np.arange(n)%12,north=np.arange(n)>=sizes[0],
           class_label=np.zeros(n,dtype="i1"),feh=np.full(n,-.5),
           specdis_teff=np.full(n,4500.),spdist_teff=np.full(n,np.nan),
           chosen=np.full(n,CHANNELS.index("specdis")),common_observed_r=np.full(n,20.5),
           gaia_signed_quality=np.zeros(n,bool))
    good=np.repeat([[12.,.2]],n,axis=0)
    missing=np.full_like(good,np.nan)
    refs=dict(chosen=good,gaia=missing,specdis=good,spdist=missing)
    a=np.repeat([[-1.,.2,.09,1.,1.,.4,.8,.8,.66]],n,axis=0)
    b=a.copy()
    b[:,0]+=np.repeat([.05,.01],sizes)
    model=dict(supported=np.ones(n,bool),parallax=np.full((n,3),np.nan))
    metrics=dict(C=dict(model,score=dict(chosen=a,specdis=a,gaia=a*np.nan,spdist=a*np.nan)),
                 CM=dict(model,score=dict(chosen=b,specdis=b,gaia=b*np.nan,spdist=b*np.nan)))
    pair,_,scores=field_tables(p,refs,metrics,[("C","CM",np.ones(n,bool),"optical_core")],include_cross=False)
    assert scores[0]["passed"]
    np.testing.assert_allclose(scores[0]["global_gain"],.03)
    weighted=next(r["gain"] for r in pair if r["reference"]=="chosen" and r["domain"]=="all")
    assert weighted<.03
