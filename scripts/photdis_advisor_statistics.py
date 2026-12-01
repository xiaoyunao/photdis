"""Reference-convolved, paired evaluations for the advisor experiment."""

from functools import lru_cache

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtr

from photdis.baseline_v1 import quantiles_interpolated
from photdis.v3.metrics import histogram_parallax
from photdis_advisor_roster import PROTOCOL
from photdis_closeout_common import block_draws, ess, interval, quantile
from unified_sample_population import GROUPS, phase_group
from unified_sample_production import histogram_cdf
from unified_sample_references import C as REFERENCE_CONFIG
from unified_sample_training_pool import CHANNELS

P_NAMES = tuple(GROUPS)
M_NAMES = ("r<18","18–20","20–21")
D_NAMES = ("<2","2–5","5–10",">=10")
REF_NAMES = ("gaia","specdis","spdist")
SYSTEM_SIG = REFERENCE_CONFIG["gaia"]["geometry_systematic_mas"]
MU_LAYER = 10+5*np.log10([2.,5.,10.])


def normal_log_score(edges,mass,center,sigma):
    lo,hi=(edges[:,:-1]-center[:,None])/sigma[:,None],(edges[:,1:]-center[:,None])/sigma[:,None]
    a=np.where(lo>0,log_ndtr(-lo),log_ndtr(hi))
    b=np.where(lo>0,log_ndtr(-hi),log_ndtr(lo))
    with np.errstate(divide="ignore",invalid="ignore"):
        likelihood=a+np.log(-np.expm1(np.minimum(b-a,0.)))
        density=np.log(mass.astype("f8"))-np.log(np.diff(edges,axis=1))
    return logsumexp(density+likelihood,axis=1)-np.log(mass.sum(axis=1,dtype="f8"))


@lru_cache(maxsize=4)
def legendre(order):
    return np.polynomial.legendre.leggauss(order)


def spatial_density(edges,longitude,latitude,kind,order=8):
    """Bin-mean log spatial weight in distance modulus, including d-cubed."""
    node,w=legendre(order)
    point=edges[:,:-1,None]+np.diff(edges,axis=1)[:,:,None]*(node+1)/2
    log_d=(np.log(10)/5)*(point-10)
    d=np.exp(log_d)
    l,b=np.deg2rad(longitude)[:,None,None],np.deg2rad(latitude)[:,None,None]
    projection=d*np.cos(b)
    height=d*np.sin(b)+.025
    radius=np.hypot(8-projection*np.cos(l),projection*np.sin(l))
    if kind=="D":
        density=np.logaddexp(-(radius-8)/2.6-abs(height)/.3,
                             np.log(.12)-(radius-8)/3.6-abs(height)/.9)
    else:
        q=np.hypot(radius,height/.64)
        density=-2.8*np.log(q/8)-(q/100)**2
    return logsumexp(3*log_d+density+np.log(w/2),axis=2)


def spatial_pdf(z,p,kind):
    mass=np.empty_like(z["mass"])
    eff=np.empty(len(mass))
    residuals=[]
    check_count=0
    for j in range(0,len(mass),384):
        s=slice(j,j+384)
        i=z["row"][s]
        e=z["mu_edges"][s]
        original=z["mass"][s].astype("f8")
        logw=spatial_density(e,p["l"][i],p["b"][i],kind)
        with np.errstate(divide="ignore"):
            q=np.log(original)-np.log(original.sum(axis=1,keepdims=True))
        norm=logsumexp(q+logw,axis=1)
        mass[s]=np.exp(q+logw-norm[:,None])
        eff[s]=np.exp(2*norm-logsumexp(q+2*logw,axis=1))
        if j==0 and len(i):
            fine=spatial_density(e[:64],p["l"][i[:64]],p["b"][i[:64]],kind,32)
            end=min(64,len(i))
            new=np.exp(q[:end]+fine-logsumexp(q[:end]+fine,axis=1)[:,None])
            original_comparison=mass[s][:end]
            residuals.append(float(np.max(np.sum(abs(new-original_comparison),axis=1))))
            check_count+=end
    np.testing.assert_allclose(mass.sum(axis=1,dtype="f8"),1,rtol=0,atol=1e-7)
    assert not np.any((z["mass"]==0)&(mass!=0))
    # Histogram interpolation expects a shared zero origin, added back by row.
    q=quantiles_interpolated(mass,z["mu_edges"][0]-z["mu_edges"][0,0])+z["mu_edges"][:,:1]
    old=z["mass"]
    start=np.argmax(old>0,axis=1)
    last=old.shape[1]-1-np.argmax(old[:,::-1]>0,axis=1)
    bad=(start>=last-1)
    i=np.arange(len(old))
    def endpoints(t):
        return np.column_stack((t[:,:2].sum(axis=1),t[:,-2:].sum(axis=1),
                                t[i,start]+np.where(start<last,t[i,np.minimum(start+1,last)],0),
                                t[i,last]+np.where(start<last,t[i,np.maximum(last-1,start)],0)))
    audit=dict(old_edge_mass=endpoints(old),new_edge_mass=endpoints(mass),short_nonzero_support=bad,
               effective_fraction=eff,quadrature_l1_max=max(residuals,default=0.),quadrature_test_n=check_count)
    return dict(z,mass=mass,mu=q),audit


def chosen_refs(p,offsets):
    size=len(p["ls_id"])
    refs={}
    channels = np.full((size,2),np.nan)
    for name in REF_NAMES:
        quality=p["gaia_geometry_quality" if name=="gaia" else f"{name}_qualified"]
        ref=np.column_stack((p[f"{name}_mu"]+offsets[name],p[f"{name}_sigma_mu"]))
        ref[~quality] = np.nan
        refs[name]=ref
        channels[p["chosen"]==CHANNELS.index(name)]=ref[p["chosen"]==CHANNELS.index(name)]
    np.testing.assert_allclose(channels[:,0],p["label_mu"],atol=2e-6)
    refs["chosen"]=channels
    return refs


def evaluate(p,z,refs,signed=True):
    rows=z["row"]
    q=z["mu"]
    n=len(p["ls_id"])
    arrays={}
    for name,ref in refs.items():
        result=np.full((n,9),np.nan)
        ok=np.flatnonzero(np.isfinite(ref[rows]).all(axis=1)&(ref[rows,1]>0))
        ii=rows[ok]
        mu,err=ref[ii].T
        qq=q[ok]
        delta=qq[:,2]-mu
        result[ii,1:]=np.column_stack((delta,np.expm1(np.log(10)*delta/5),
                        ((mu>=qq[:,1])&(mu<=qq[:,3])),((mu>=qq[:,0])&(mu<=qq[:,4])),
                        qq[:,3]-qq[:,1],qq[:,4]-qq[:,0], np.full(len(ii),np.nan),
                        ndtr((qq[:,3]-mu)/err)-ndtr((qq[:,1]-mu)/err)))
        for j in range(0,len(ok),512):
            ix=ok[j:j+512]
            selected=rows[ix]
            e,m=z["mu_edges"][ix],z["mass"][ix]
            center,sigma=ref[selected].T
            result[selected,0]=normal_log_score(e,m,center,sigma)
            result[selected,7]=histogram_cdf(e,m,center+.5)-histogram_cdf(e,m,center-.5)
        arrays[name]=result
    parallax=np.full((n,3),np.nan)
    if signed:
        for j in np.flatnonzero(p["gaia_signed_quality"][rows]):
            i=rows[j]
            value=p["gaia_parallax_corrected"][i]
            error=np.hypot(p["gaia_parallax_error"][i],SYSTEM_SIG)
            result=histogram_parallax(z["mu_edges"][j],z["mass"][j],value,error)
            parallax[i]=result["log_score"],result["pit"],result["negative"]
    shells=np.full((n,4),np.nan)
    shells[rows]=np.diff([np.zeros(len(rows)),*[histogram_cdf(z["mu_edges"],z["mass"],x) for x in MU_LAYER],
                          np.ones(len(rows))],axis=0).T
    return arrays,parallax,shells


def weighted_mid(x,w):
    return quantile(x,w,[.5])[0]


def summarize(a,w):
    if not len(a):
        return {}
    avg=lambda x:float(np.average(x,weights=w))
    med=weighted_mid(a[:,2],w)
    return dict(mean_log_score=avg(a[:,0]), bias_mu=weighted_mid(a[:,1],w),
                sigma_rel=1.4826*weighted_mid(abs(a[:,2]-med),w), tail=avg(abs(a[:,1])>1),
                center68=avg(a[:,3]), center95=avg(a[:,4]),width68=weighted_mid(a[:,5],w),width95=weighted_mid(a[:,6],w),
                within_half_mag=avg(a[:,7]), interval68_reference_probability=avg(a[:,8]))


def averages(numerator,denominator):
    with np.errstate(divide="ignore",invalid="ignore"):
        return numerator/denominator


def paired_delta(a,b,w,block,draws,*,full_metrics=True):
    a,b=np.asarray(a),np.asarray(b)
    count=draws.shape[1]
    wt=np.bincount(block,w,minlength=count)
    delta=b[:,0]-a[:,0]
    dl=np.bincount(block,w*delta,minlength=count)
    tot=wt.sum()
    if not tot:
        return {},None,None
    boot=averages(draws@dl,draws@wt)
    loo=averages(dl.sum()-dl,tot-wt)
    active=wt>0
    lo,hi=interval(boot)
    vals=loo[active]
    result=dict(gain=dl.sum()/tot,gain_low95=lo,gain_high95=hi,
                gain_bootstrap_se=np.nanstd(boot,ddof=1),block_delete_min=np.nanmin(vals) if np.isfinite(vals).any() else None,
                block_delete_max=np.nanmax(vals) if np.isfinite(vals).any() else None)
    if full_metrics:
        tail=abs(b[:,1])>1
        base=abs(a[:,1])>1
        dt=np.bincount(block,w*(tail.astype(float)-base),minlength=count)
        lt,ut=interval(averages(draws@dt,draws@wt))
        result.update(tail_change=dt.sum()/tot,tail_change_low95=lt,tail_change_high95=ut,
                      abs_bias_worsening=abs(weighted_mid(b[:,1],w))-abs(weighted_mid(a[:,1],w)))
    return result,boot,loo


def compare_pair(p,first,second,common,selector,block,draws,*,requested=None):
    w=p["weight"].astype("f8")
    rows=np.flatnonzero(common & selector & np.isfinite(first[:,0]+second[:,0]))
    requested=selector if requested is None else requested & selector
    a,b=first[rows],second[rows]
    summ=dict(requested=int(requested.sum()),common_n=len(rows),ess=ess(w[rows]),blocks=len(np.unique(block[rows])))
    for prefix,item in (("base",a),("candidate",b)):
        summ.update({f"{prefix}_{k}":v for k,v in summarize(item,w[rows]).items()})
    result, boot, delete=paired_delta(a,b,w[rows],block[rows],draws)
    summ.update(result)
    return summ,boot,delete


def field_tables(p,refs,metrics,panels,*,include_cross=True,requested_masks=None):
    labels,block,draws=block_draws(p["sky_block"])
    population=phase_group(p)
    mag=np.digitize(p["common_observed_r"],[18,20])
    chosen=p["chosen"]
    temp=np.where(np.isfinite(p["specdis_teff"]),p["specdis_teff"],p["spdist_teff"])
    lo_teff,hi_teff=PROTOCOL["spectroscopic_K_giant_teff_K"]
    contrasts, all_cells, decisions = [], [], {}
    for base,cand,allowed,context in panels:
        key=f"{cand}-{base}"
        a,b=metrics[base]["score"],metrics[cand]["score"]
        supports=metrics[base]["supported"] & metrics[cand]["supported"]
        ok=allowed & supports if not context.startswith("stress") else allowed
        glob,boot,delete=[],[],[]
        requested = p["q12"] if context == "Q12" else allowed if context.startswith("Q") else np.ones(len(chosen),bool)
        if requested_masks is not None:
            requested = requested_masks[context]
        domain=(chosen>=0)&allowed
        for ref,ch,north,cls,rb in ((r,CHANNELS.index(r),s,k,i) for r in REF_NAMES for s in (False,True)
                                  for k in range(len(P_NAMES)) for i in range(3)):
            mask=(chosen==ch)&(p["north"]==north)&(population==cls)&(mag==rb)
            row,bt,dl=compare_pair(p,a["chosen"],b["chosen"],ok,mask,block,draws,requested=requested)
            used=row["common_n"]>=PROTOCOL["minimum_common_per_global_cell"]
            all_cells.append(dict(base=base,candidate=cand,contrast=key,selection=context,reference=ref,
                                  hemisphere="north" if north else "south",population=P_NAMES[cls],magnitude=M_NAMES[rb],global_cell=used,**row))
            if used:
                glob.append(row)
                boot.append(bt)
                delete.append(dl)
        global_result={}
        if glob:
            boots=np.mean(boot,axis=0)
            dels=np.mean(delete,axis=0)
            l,h=interval(boots)
            useful=np.isin(labels,p["sky_block"][ok&domain])
            global_result=dict(global_cells=len(glob),global_gain=np.mean([row["gain"] for row in glob]),
                 global_low95=l,global_high95=h,global_bootstrap_se=np.nanstd(boots,ddof=1),
                 global_valid_bootstrap=int(np.isfinite(boots).sum()),
                 global_delete_min=np.nanmin(dels[useful]) if np.isfinite(dels[useful]).any() else None,
                 global_delete_max=np.nanmax(dels[useful]) if np.isfinite(dels[useful]).any() else None,
                 global_undefined_deletion=int((~np.isfinite(dels[useful])).sum()))
        focus={}
        for channel in ("chosen",*REF_NAMES):
            distance=np.digitize(refs[channel][:,0],MU_LAYER)
            have=np.isfinite(refs[channel][:,0])
            masks=dict(all=have, ordinary_dwarf=have&(population==0), metal_poor_dwarf=have&(population==1),
                       giant_5_10=have&(population==3)&(distance==2), K_giant=have&(population==3)&(temp>=lo_teff)&(temp<=hi_teff),
                       intermediate=have&(population==4), faint_20_21=have&(mag==2), near_lt2=have&(distance==0))
            masks.update({f"r:{label}":have&(mag==k) for k,label in enumerate(M_NAMES)})
            masks.update({f"class:{label}":have&(population==k) for k,label in enumerate(P_NAMES)})
            masks.update({f"distance:{label}":have&(distance==k) for k,label in enumerate(D_NAMES)})
            masks.update({"north":have&p["north"],"south":have&~p["north"]})
            if context in ("Q12","Q1","Q1_only"):
                n_bands=2 if context=="Q12" else 1
                lower=np.min(p["wise_snr"][:,:n_bands],axis=1)
                masks.update(snr_5_10=have&(lower>=5)&(lower<10),snr_ge10=have&(lower>=10))
            if include_cross and not context.startswith("stress"):
                for side in (False,True):
                    for k,label in enumerate(P_NAMES):
                        for i,m in enumerate(M_NAMES):
                            for j,d in enumerate(D_NAMES):
                                mask=have&(population==k)&(p["north"]==side)&(mag==i)&(distance==j)
                                if mask.any():
                                    masks[f"{'north' if side else 'south'}|{label}|{m}|{d}"]=mask
            for section,mask in masks.items():
                row,_,_=compare_pair(p,a[channel],b[channel],ok,mask,block,draws,requested=requested)
                row.update(base_supported=int((mask&requested&metrics[base]["supported"]).sum()),
                           candidate_supported=int((mask&requested&metrics[cand]["supported"]).sum()))
                contrasts.append(dict(base=base,candidate=cand,selection=context,reference=channel,domain=section,**row))
                if channel=="chosen":
                    focus[section]=row
        signed=p["gaia_signed_quality"]
        aa,bb=(metrics[m]["parallax"] for m in (base,cand))
        signed_groups={"all":signed,"north":signed&p["north"],"south":signed&~p["north"]}
        signed_groups.update({f"r:{n}": signed&(mag==i) for i,n in enumerate(M_NAMES)})
        signed_groups.update({f"class:{n}": signed&(population==i) for i,n in enumerate(P_NAMES)})
        for name,group in signed_groups.items():
            use=ok&group&np.isfinite(aa[:,0]+bb[:,0])
            line=dict(base=base,candidate=cand,selection=context,reference="gaia_signed",domain=name,
                      requested=int((group&requested).sum()), common_n=int(use.sum()),
                      ess=ess(p["weight"][use]),blocks=len(np.unique(block[use])),
                      negative_observed=int((p["gaia_parallax_corrected"][use]<0).sum()) if use.any() else 0)
            if use.any():
                dd,*_=paired_delta(aa[use],bb[use],p["weight"][use],block[use],draws,full_metrics=False)
                line.update(base_mean_log_score=np.average(aa[use,0],weights=p["weight"][use]),
                            candidate_mean_log_score=np.average(bb[use,0],weights=p["weight"][use]),**dd)
            contrasts.append(line)
        guards={name:guard(focus[name]) for name in ("ordinary_dwarf","faint_20_21")}
        global_min=global_result.get("global_delete_min")
        global_blocks=len(np.unique(block[ok&domain]))
        stat=(global_result.get("global_low95",-np.inf)>0 and
                (global_blocks<10 or (global_min is not None and global_min>0 and not global_result["global_undefined_deletion"])))
        decisions[(key,context)]=dict(contrast=key,selection=context,global_blocks=global_blocks,
                  statistics_pass=bool(stat),distance_guards=guards,passed=bool(stat and all(guards.values())),**global_result)
    return contrasts,all_cells,list(decisions.values())


def guard(row):
    limits=PROTOCOL["distance_guards"]
    return bool(row.get("tail_change_high95",np.inf)<=limits["tail_worsening_upper95"] and
                row.get("abs_bias_worsening",np.inf)<=limits["abs_median_mu_worsening_mag"])
