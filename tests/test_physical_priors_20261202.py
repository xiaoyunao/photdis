"""Small direct integrations protecting the shared physical distance and held-band scores."""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import norm

repo=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(repo/"scripts/physical_priors_20261202"),str(repo/"scripts"),str(repo/"src")]
from physics import integrate,space,predictive,LOGF_MIN,LOGF_STEP,F_BINS,RATE
from templates import DENS
from frames import ranked


def test_flux_grid_and_branch_integrals():
    mu=np.linspace(6.,10.,81)
    scale=10**(-.4*mu)
    templates=np.array([[700.,650.,400.,500.,460.],[1250.,800.,900.,710.,520.],[420.,500.,600.,400.,460.]])
    weights=np.arange(1,34,dtype=float).reshape(3,11)/40
    gravity=np.array([0,1,2])
    obs=np.array([.51,.40,.45])
    inv=np.array([[56.,-3.,1.],[-3.,41.,2.],[1.,2.,47.]])
    sp=space(mu,65.,33.)
    model,branch,held,chi=integrate(obs,inv,templates,weights,gravity,mu,scale,sp,2,True)
    dif=obs-templates[:,None,:3]*scale[None,:,None]
    like=np.exp(-.5*(np.einsum("tib,bc,tic->ti",dif,inv,dif)-chi))
    priors=[weights[:,:3]@sp.T,weights[:,2,None]*sp[:,2],
            (weights[:,:3]@DENS)[:,None]*(10**(.6*(mu-10))),
            weights[:,3:6]@sp.T,weights[:,8,None]*sp.sum(1),weights[:,8,None]*np.ones(len(mu))]
    for j,pr in enumerate(priors):
        all_weights=like*pr
        np.testing.assert_allclose(model[j],all_weights.sum(0),rtol=2e-12)
        np.testing.assert_allclose(branch[j],all_weights.sum(1),rtol=2e-12)
        if j<2:np.testing.assert_allclose(held[j].sum(-1),np.repeat(branch[j,:,None],2,axis=1))


def test_one_band_predictive_preserves_signed_observation():
    hist=np.zeros(F_BINS);hist[1500]=2.
    mean=np.exp(LOGF_MIN+1500*LOGF_STEP)*.8
    sigma=np.hypot(.21,mean*RATE*.035)
    answer=predictive(hist,.8,-.04,.21,.035)
    np.testing.assert_allclose(answer[:3],[norm.logpdf(-.04,mean,sigma),-.04-mean,norm.cdf(-.04,mean,sigma)])
    np.testing.assert_allclose(answer[3:],norm.ppf([.025,.16,.5,.84,.975],mean,sigma))


def test_stratified_inclusion_closes_and_is_order_invariant():
    ids=np.arange(100,704)
    labels=np.column_stack((ids%3,ids%7))
    rows,prob=ranked({"ls_id":ids},labels,128)
    assert len(rows)==128
    np.testing.assert_allclose(np.sum(1/prob[rows]),len(ids))
    perm=np.random.default_rng(31).permutation(len(ids))
    inv,p2=ranked({"ls_id":ids[perm]},labels[perm],128)
    np.testing.assert_array_equal(np.sort(ids[rows]),np.sort(ids[perm][inv]))
    np.testing.assert_array_equal(p2,prob[perm])
