"""Conditional parallax scores for stars admitted through a measured S/N interval."""
import numpy as np
from scipy.special import log_ndtr,logsumexp
from photdis.v3.metrics import histogram_parallax
from photdis_advisor_statistics import legendre,paired_delta


def log_selection(edges,mass,sigma,low,high):
    node,weight=legendre(16)
    mu=(edges[1:,None]+edges[:-1,None])/2+np.diff(edges)[:,None]*node/2
    true=10**((10-mu)/5)
    a=low-true/sigma
    if np.isinf(high):
        log_probability=log_ndtr(-a)
    else:
        b=high-true/sigma
        upper=np.where(a>0,log_ndtr(-a),log_ndtr(b))
        lower=np.where(a>0,log_ndtr(-b),log_ndtr(a))
        with np.errstate(divide='ignore',invalid='ignore'):
            log_probability=upper+np.log(-np.expm1(np.minimum(lower-upper,0.)))
    with np.errstate(divide='ignore'):
        return logsumexp(np.log(mass.astype(float)/mass.sum())[:,None]+np.log(weight/2)+log_probability)


def scores(z,p,raw=None):
    c=p.get('gaia_parallax_corrected',p.get('parallax_corrected'))
    e=np.hypot(p.get('gaia_parallax_error',p.get('parallax_error')),.015)
    snr=p['gaia_snr_new']
    result=np.full(len(snr),np.nan)
    for j,i in enumerate(z['row']):
        if not snr[i]>=10:continue
        low,high=(10,20) if snr[i]<20 else (20,np.inf)
        edges,mass=z['mu_edges'][j],z['mass'][j]
        ll=raw[i] if raw is not None else np.nan
        if not np.isfinite(ll):ll=histogram_parallax(edges,mass,c[i],e[i])['log_score']
        result[i]=ll-log_selection(edges,mass,e[i],low,high)
    return result


def comparison(a,b,mask,p,block,draw):
    keep=mask&np.isfinite(a+b)
    w=p['weight'][keep]
    if not len(w):return dict(conditional_parallax_n=0)
    change,*_=paired_delta(a[keep,None],b[keep,None],w,block[keep],draw,full_metrics=False)
    return dict(conditional_parallax_n=len(w),base_conditional_parallax=np.average(a[keep],weights=w),
              candidate_conditional_parallax=np.average(b[keep],weights=w),
              conditional_parallax_gain=change['gain'],conditional_parallax_low95=change['gain_low95'],
              conditional_parallax_high95=change['gain_high95'])
