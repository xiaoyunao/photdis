"""One development calibration and one frozen physical evaluation per selected identity."""
import argparse
import os
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np
from scipy.special import logsumexp
from common import *
from frames import ROLES, SURVEY_FIELDS, sample
from physics import *


def anchor_calibration():
    p=sample("development_fields",1500)
    good=(p["chosen"]==0)&(p["label_sigma_mu"]<.12)
    ix=np.flatnonzero(good)[:256]
    if len(ix)<30: raise ValueError("insufficient independent absolute-scale standards")
    q=subgroup(p,ix)
    a=read(ROOT/"templates/population.npz")
    mag=a["mag"][:,:3].astype(float)
    weight=a["weights"][:,:3].astype(float)@DENS
    logw=np.log(np.maximum(weight,1e-300))
    f,cov=photometry(q,np.full(3,.04))
    residual=[]
    for i,ref in enumerate(q["label_mu"]):
        # Marginalize the common distance direction in the small-error absolute-magnitude anchor.
        obs=q["common_mag0"][i]-ref
        c=cov[i]/(RATE**2*f[i,:,None]*f[i,None,:])+q["label_sigma_mu"][i]**2
        d=obs-mag
        score=logw-.5*np.sum((d@np.linalg.inv(c))*d,axis=1)
        residual.append(np.exp(score-logsumexp(score))@d)
    r=np.array(residual); center=np.median(r,axis=0)
    scatter=np.maximum(.035,1.4826*np.median(abs(r-center),axis=0))
    atomic_npz(ROOT/"optical_anchors.npz",ls_id=q["ls_id"],mu=q["label_mu"],error=q["label_sigma_mu"],residual=r,
               colour=np.diff(-q["common_mag0"],axis=1),feh=q["feh"],class_label=q["class_label"])
    return dict(offset=np.r_[center,0.,0.].tolist(),scatter=np.r_[scatter,.04,.04].tolist(),n=len(q["ls_id"]),
                anchor_sha256=sha(ROOT/"optical_anchors.npz"))


def model_state(cal):
    lib=compress(None,np.array(cal["offset"]))
    flux,w,classes=lib
    per=np.stack([w[classes==j].sum(0) for j in range(3)])
    return lib,per


def prior(per,sp,mu,cluster):
    cols=[per[:,:3]@sp.sum(0),per[:,2]*sp[:,2].sum(),(per[:,:3]@np.array(DENS))*np.sum(10**(.6*(mu-10))),
          per[:,3:6]@sp.sum(0)]
    if cluster>=0: cols.extend((per[:,6+cluster]*sp.sum(),per[:,6+cluster]*len(mu)))
    return np.asarray(cols)


def setup(p,cal,lib,per,step,limits):
    global STATE
    f,c=photometry(p,np.array(cal["scatter"][:3]))
    lo,hi=limits
    edges=np.linspace(lo,hi,int(round((hi-lo)/step))+1)
    mu=(edges[:-1]+edges[1:])/2
    cluster=np.array([SYSTEMS.index(x) for x in p["system"]]) if "system" in p else np.full(len(f),-1)
    STATE=(p,cal,lib,per,mu,10**(-.4*mu),f,np.linalg.inv(c),np.linalg.slogdet(c)[1],cluster)
    return edges


def one(i):
    p,cal,(templates,weights,classes),per,mu,scale,flux,precision,ldet,clusters=STATE
    ci=clusters[i]; sp=space(mu,p["l"][i],p["b"][i])
    want="held_valid" in p
    w,z,h,chi=integrate(flux[i],precision[i],templates,weights,classes,mu,scale,sp,ci,want)
    pi=prior(per,sp,mu,ci)
    norm=z.sum(1)
    np.testing.assert_allclose(w.sum(1),norm,rtol=3e-9)
    if not (norm>0).all(): raise ValueError(f"Unresolved physical quadrature {p['ls_id'][i]}")
    lognorm=-.5*(chi+ldet[i]+3*np.log(2*np.pi))
    log_z=np.log(np.maximum(z,np.finfo(float).tiny))-np.log(pi.sum(1))[:,None]+lognorm
    pi=pi/pi.sum(1)[:,None]
    post=z/norm[:,None]
    mass=w/norm[:,None]
    predictive_values=np.full((2,2,8),np.nan)
    held_branch=np.full((2,2,3),np.nan)
    if want:
        for k in range(2):
            for b in range(2):
                if p["held_valid"][i,b]:
                    hist=h[k,:,b]
                    y=p["held_flux"][i,b]; e=p["held_err"][i,b]
                    predictive_values[k,b]=predictive(hist.sum(0),flux[i,0],y,e,cal["scatter"][3+b])
                    centers=flux[i,0]*np.exp(LOGF_MIN+np.arange(F_BINS)*LOGF_STEP)
                    sig=np.hypot(e,cal["scatter"][3+b]*RATE*centers)
                    loglike=-.5*((y-centers)/sig)**2-np.log(sig)
                    with np.errstate(divide="ignore"):
                        joint=logsumexp(np.log(hist)+loglike,axis=1)
                    held_branch[k,b]=np.exp(joint-logsumexp(joint))
    return mass.astype("f8"),post,pi,log_z,chi,predictive_values,held_branch


def run_rows(p,cal,state,step,limits,workers=1):
    edges=setup(p,cal,*state,step,limits)
    if workers==1: rows=list(map(one,range(len(p["ls_id"]))))
    else:
        with ProcessPoolExecutor(workers,mp_context=get_context("fork")) as executor:
            rows=list(executor.map(one,range(len(p["ls_id"])),chunksize=12))
    mass,post,pi,z,chi,held,held_branch=map(np.stack,zip(*rows))
    qs=quantiles(mass,edges)
    shells=np.diff(np.concatenate([np.zeros((*mass.shape[:2],1)),cdf_values(mass,edges,10+5*np.log10([2.,5.,10.])),
                                    np.ones((*mass.shape[:2],1))],axis=2),axis=2)
    return dict(ls_id=p["ls_id"],TYPE=p["TYPE"],edges=edges,mass=mass,mu=qs,branch=post,prior_branch=pi,log_branch_evidence=z,
                min_chi2=chi,misfit=chi>16,boundary=np.stack((mass[:,:,:2].sum(2),mass[:,:,-2:].sum(2)),axis=2),
                shells=shells,held_predictive=held,held_branch=held_branch)


def quantiles(mass,edges):
    flat=mass.reshape(-1,mass.shape[-1])
    return np.asarray([np.interp([.025,.16,.5,.84,.975],np.r_[0,np.cumsum(row)],edges) for row in flat]).reshape(*mass.shape[:2],5)


def cdf_values(mass,edges,x):
    loc=np.clip(np.searchsorted(edges,x,side="right")-1,0,len(edges)-2)
    cumulative=np.concatenate((np.zeros((*mass.shape[:2],1)),np.cumsum(mass,axis=2)),axis=2)
    return cumulative[:,:,loc]+mass[:,:,loc]*np.clip((x-edges[loc])/np.diff(edges)[loc],0,1)


def pilot(workers):
    cal=anchor_calibration()
    state=model_state(cal)
    p=sample("development_fields",128)
    run_rows(subgroup(p,[0]),cal,state,.05,[0,25])  # exclude JIT start from per-source timing
    begin=time.monotonic()
    normal=run_rows(p,cal,state,.05,[0,25],workers)
    cpu_est=(time.monotonic()-begin)*workers/128.
    finer=run_rows(p,cal,state,.025,[-2,27],workers)
    delta=abs(normal["mu"][:,:,2]-finer["mu"][:,:,2])
    usefine=np.quantile(delta,.95)>.025 or np.max(normal["boundary"][:,:2])>.005
    step,limits=(.025,[-2,27]) if usefine else (.05,[0,25])
    check=run_rows(subgroup(p,np.arange(16)),cal,state,step/2,limits,workers)
    compare=(finer if usefine else normal)["mu"][:16,:,2]
    enddiff=np.abs(check["mu"][:,:,2]-compare)
    if np.quantile(enddiff,.95)>.025:
        step/=2
    # HSC i/y offsets from actual, disjoint bright development microblocks only.
    held_cal=[]
    for field in SURVEY_FIELDS:
        q=sample(field,96,bright=True)
        if not len(q["ls_id"]): continue
        z=run_rows(q,cal,state,step,limits,workers)["held_predictive"][:,0,:,:]
        pred=z[:,:,5]
        with np.errstate(invalid="ignore",divide="ignore"):
            resid=-2.5*np.log10(q["held_flux"]/pred)
        held_cal.extend(resid)
        atomic_npz(ROOT/f"{field}_calibration.npz",ls_id=q["ls_id"],observed=q["held_flux"],pred=pred,residual=resid)
    resid=np.array(held_cal)
    for b in range(2):
        y=resid[:,b]; y=y[np.isfinite(y)]
        if len(y)>=30:
            d=np.median(y); cal["offset"][3+b]=float(d)
            cal["scatter"][3+b]=float(max(.035,1.4826*np.median(abs(y-d))))
    # Cost includes margin for differential W1-free HSC flux integration and long tails.
    cap=dict(development_fields=5000,fixed_review_fields=15000,development_clusters=1000,fixed_review_clusters=2000,
             faint=6000,**{field:1500 for field in SURVEY_FIELDS})
    factor=min(1.,(20*3600)/(44000*max(.10,cpu_est)*(2 if usefine else 1)*2.))
    counts={k:max(64,int(v*factor)) for k,v in cap.items()}
    folder=ROOT/"rosters"; folder.mkdir(exist_ok=True)
    bindings={}
    for role in ROLES:
        q=sample(role,counts[role]); path=folder/f"{role}.npz"
        assert (q["TYPE"]==b"PSF").all() and len(np.unique(q["ls_id"]))==len(q["ls_id"])
        atomic_npz(path,**q)
        bindings[role]=dict(n=len(q["ls_id"]),sha256=sha(path))
    save_json(OUT/"protocol.json",dict(baseline="c7b6675ade4493cca7a86b440f992d2b299d48c6",
              templates=doc(OUT/"template_population.json"),calibration=cal,mu_step=step,mu_limits=limits,
              cost_cpu_seconds_per_source=cpu_est,pilot128_ids=p["ls_id"],grid_median_change_q50_q95_max=np.quantile(delta,[.5,.95,1]),
              final_refinement16_q95=np.quantile(enddiff,.95),rosters=bindings,caps=counts,seed=20261202,
              fixed_review="previously opened role; frozen parameters and identities before this physical review",
              cutoff="Delta chi2 380; finite stellar PDFs retained including min chi2 >16 flag"))
    print("Frozen",counts,cpu_est,step,limits,flush=True)


def role_run(role,workers):
    protocol=doc(OUT/"protocol.json")
    path=ROOT/"rosters"/f"{role}.npz"
    p=read(verified_input(path,OUT/"protocol.json",protocol["rosters"][role]["sha256"]))
    cal=protocol["calibration"]
    state=model_state(cal)
    folder=ROOT/"predictions"; folder.mkdir(exist_ok=True)
    for start_ix in range(0,len(p["ls_id"]),384):
        dest=folder/f"{role}_{start_ix:06}.npz"
        stamp=dest.with_suffix(".json")
        if stamp.exists():
            info=doc(stamp)
            assert info["protocol"]==sha(OUT/"protocol.json") and sha(dest)==info["sha256"]
            continue
        s=subgroup(p,slice(start_ix,start_ix+384))
        result=run_rows(s,cal,state,protocol["mu_step"],protocol["mu_limits"],workers)
        atomic_npz(dest,**result)
        save_json(stamp,dict(n=len(s["ls_id"]),sha256=sha(dest),protocol=sha(OUT/"protocol.json")))
        print(role,start_ix,len(s["ls_id"]),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(); parser.add_argument("role",nargs="+");parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args();start()
    for role in args.role:
        if role=="pilot":pilot(args.workers)
        else: role_run(role,args.workers)
