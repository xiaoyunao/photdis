"""Reference calibration and probability-sample coverage of the final A heads."""
import sys
import numpy as np
import pandas as pd
from scipy.special import ndtr

from final_a import assemble
from mixed_common import atomic_npz, digest, require_compute, save_json
from photdis_advisor_statistics import evaluate, summarize, SYSTEM_SIG, legendre, phase_group, chosen_refs
from photdis_closeout_common import ess, quantile, block_draws, interval
from prepare import DEC3, FROZEN, GAIA, ROOT, R_EDGES, GR_EDGES, checked, doc
from unified_sample_training_pool import selected_labels
from unified_sample_population import GROUPS
from unified_sample_production import layers, DISTANCE_EDGES
from truncation import log_selection

TAB=ROOT/'tables'


def read_predictions(role,p):
    dest=ROOT/'A'/role
    parts=[]
    receipts=doc(dest/'complete.json')
    for (path,receipt) in zip(sorted(dest.glob('*.npz')),receipts,strict=True):
        z=checked(path,receipt['sha256'])
        first=int(path.stem)
        n=len(z['ls_id'])
        np.testing.assert_array_equal(z['ls_id'],p['ls_id'][first:first+n])
        np.testing.assert_array_equal(z['use_w1'],p['use_w1'][first:first+n])
        parts.append((first+z['row'],z))
    out=assemble(p,parts)
    assert sum(x['n'] for x in receipts)==len(p['ls_id'])
    return out


def axes(p):
    r=p['common_observed_r']
    gr=p['common_mag0'][:,0]-p['common_mag0'][:,1]
    return np.digitize(r,R_EDGES[1:-1]),np.digitize(gr,GR_EDGES[1:-1])


def cut_labels(edges):
    return [f'{a:g}:{b:g}' for a,b in zip(edges[:-1],edges[1:])]


def groups(p,classification=False):
    r,gr=axes(p)
    masks={'all':np.ones(len(r),bool),'north':p['north'],'south':~p['north']}
    for name,x,labels in [('r',r,cut_labels(R_EDGES)),('g-r',gr,cut_labels(GR_EDGES))]:
        for j,l in enumerate(labels):
            masks[f'{name}:{l}']=x==j
    for name,side in [('north',p['north']),('south',~p['north'])]:
        for j,l in enumerate(cut_labels(R_EDGES)):
            masks[f'{name}/r:{l}']=side&(r==j)
    if classification:
        pop=phase_group(p)
        for j,name in enumerate(GROUPS):
            masks[name]=pop==j
            for i,l in enumerate(cut_labels(R_EDGES)):
                masks[f'{name}/r:{l}']=(pop==j)&(r==i)
    return masks


def signed_selection(p,z,signed):
    raw=p['gaia_parallax_corrected']
    error=np.hypot(p['gaia_parallax_error'],SYSTEM_SIG)
    sn=raw/error
    conditional=np.full((len(raw),2),np.nan)
    for k,i in enumerate(z['row']):
        if not p['gaia_signed_quality'][i] or not sn[i]>=10:
            continue
        edge,m=z['mu_edges'][k],z['mass'][k]
        low,high=(10,20) if sn[i]<20 else (20,np.inf)
        log_norm=log_selection(edge,m,error[i],low,high)
        # Compute the selected-observation PIT by integrating directly over its
        # lower interval. Avoid subtracting almost equal unconditional PITs.
        if low<sn[i]:
            log_left=log_selection(edge,m,error[i],low,sn[i])
            pit=np.clip(np.exp(log_left-log_norm),0,1)
        else:
            pit=0.
        conditional[i]=signed[i,0]-log_norm,pit
    return sn,conditional


def distance_pit(z,ref,n):
    result=np.full(n,np.nan)
    idx=np.flatnonzero(np.isfinite(ref[z['row']]).all(1)&(ref[z['row'],1]>0))
    node,w=legendre(16)
    for block in np.array_split(idx,max(1,len(idx)//512)):
        e,m=z['mu_edges'][block],z['mass'][block].astype(float)
        rows=z['row'][block]
        point=(e[:,:-1,None]+e[:,1:,None])/2+np.diff(e,axis=1)[:,:,None]*node/2
        c,s=ref[rows].T
        cdf=ndtr((c[:,None,None]-point)/s[:,None,None])@(w/2)
        result[rows]=np.sum(cdf*m,axis=1)/m.sum(axis=1)
    return result


def reference(p,z):
    receipt=doc(DEC3/'inputs/receipt.json')['training']
    train=checked(DEC3/'inputs/representative.npz',receipt['sha256'])
    train_ids={k:np.intersect1d(p[k],train[k][train['optical20']]).size for k in ('ls_id','identity')}
    assert not any(train_ids.values()),train_ids
    save_json(TAB/'reference_independence.json',dict(overlap=train_ids,training=receipt['sha256'],
              reference=doc(ROOT/'inputs.json')['reference']['sha256'],n=len(p['ls_id'])))

    offsets=doc(FROZEN/'training/scales.json')['offset_mu']
    p['chosen'],p['label_mu'],p['label_sigma_mu']=selected_labels(p,offsets)
    refs=chosen_refs(p,offsets)
    # The Gaia likelihood is evaluated in signed parallax space below.
    dist,signed,_=evaluate(p,z,refs)
    sn,cond=signed_selection(p,z,signed)
    pit={name:distance_pit(z,refs[name],len(p['ls_id'])) for name in ('specdis','spdist')}
    pit['gaia']=cond[:,1]
    score={k:dist[k][:,0].copy() for k in refs}
    score['gaia']=cond[:,0]
    pit['chosen']=np.select([p['chosen']==i for i in range(3)],
                            [pit[key] for key in ('gaia','specdis','spdist')],default=np.nan)
    score['chosen']=np.where(p['chosen']==0,cond[:,0],dist['chosen'][:,0])
    eligible={k:np.isfinite(v).all(1)&(v[:,1]>0) for k,v in refs.items()}
    fields=['gaia_signed','gaia_snr_10_20','gaia_snr_ge20']
    extra=[p['gaia_signed_quality'],p['gaia_signed_quality']&(sn>=10)&(sn<20),p['gaia_signed_quality']&(sn>=20)]
    for i,k in enumerate(fields):
        eligible[k]=extra[i]
        score[k]=signed[:,0] if i==0 else cond[:,0]
        pit[k]=signed[:,1] if i==0 else cond[:,1]
    records=[]
    bins=[]
    for domain,mask in groups(p,True).items():
        for k,valid in eligible.items():
            requested=mask&valid
            if not requested.any():
                continue
            both=requested&np.isfinite(score[k]+pit[k])
            w=p['weight'][both]
            row=dict(reference=k,domain=domain,parent=int(mask.sum()),requested=int(requested.sum()),
                     supported=int((requested&z['supported']).sum()),common=int(both.sum()),ess=ess(w),
                     blocks=len(np.unique(p['sky_block'][both])),w1_requested=int((requested&p['use_w1']).sum()),
                     ids=digest(p['ls_id'][both]))
            if both.any():
                if k in dist:
                    row.update({x:v for x,v in summarize(dist[k][both],w).items() if x!='mean_log_score'})
                u=pit[k][both]
                center=(u>=.16)&(u<=.84)
                row.update(predictive_log_score=np.average(score[k][both],weights=w),
                           observed_PIT_median=quantile(u,w,[.5])[0],
                           observed_central68=np.average(center,weights=w),
                           observed_central95=np.average((u>=.025)&(u<=.975),weights=w))
                if domain=='all' or domain.startswith('r:'):
                    _,block,draw=block_draws(p['sky_block'][both])
                    weights=np.bincount(block,w)
                    with np.errstate(invalid='ignore',divide='ignore'):
                        lo,hi=interval((draw@np.bincount(block,w*center))/(draw@weights))
                    row.update(observed_central68_lo=lo,observed_central68_hi=hi)
                    h,_=np.histogram(np.clip(u,0,1),bins=np.arange(0,1.00001,.1),weights=w)
                    bins.extend(dict(reference=k,domain=domain,bin=j,pit_weight=v,w_total=w.sum()) for j,v in enumerate(h))
            records.append(row)
    pd.DataFrame(records).to_csv(TAB/'external_validation.csv',index=False)
    pd.DataFrame(bins).to_csv(TAB/'PIT_histograms.csv',index=False)
    m=np.full(len(p['ls_id']),np.nan)
    m[z['row']]=z['mu'][:,2]
    atomic_npz(ROOT/'reference_summary.npz',ls_id=p['ls_id'],mu=m,row=z['row'],
               pdf_layer=layers(z['mu_edges'],z['mass']))
    # Coverage of the reference roster itself in observable space; the frames differ.
    rb,cb=axes(p)
    grid=[]
    for side,hemi in [('north',p['north']),('south',~p['north'])]:
        for j,rlabel in enumerate(cut_labels(R_EDGES)):
            for i,clabel in enumerate(cut_labels(GR_EDGES)):
                use=hemi&(rb==j)&(cb==i)
                if not use.any():
                    continue
                grid.append(dict(side=side,r=rlabel,colour=clabel,reference_frame=int(use.sum()),
                                 any_pdf=int((use&z['supported']).sum()),weight=p['weight'][use].sum(),
                                 **{k:int((use&valid).sum()) for k,valid in eligible.items()}))
    pd.DataFrame(grid).to_csv(TAB/'observable_reference_coverage.csv',index=False)


def calibrated_weights(p):
    counts=pd.read_csv(GAIA/'tables/cmd_coverage.csv.gz')
    counts=counts[counts.layer=='cmd_parent'].copy()
    counts['bin']=np.digitize(counts.r_low,R_EDGES[1:-1])
    exact=counts.groupby(['side','bin']).n.sum()
    out=p['weight'].copy()
    r,_=axes(p)
    for (side,i),n in exact.items():
        use=(p['north']==(side=='north'))&(r==i)
        out[use]*=n/out[use].sum()
    np.testing.assert_allclose(out.sum(),293399980,rtol=1e-12)
    return out


def coverage(p,z):
    from photdis.baseline_v0 import summaries
    weight=calibrated_weights(p)
    n=len(weight)
    width=np.full(n,np.nan)
    width[z['row']]=z['mu'][:,3]-z['mu'][:,1]
    layer=np.zeros((n,len(DISTANCE_EDGES)-1))
    layer[z['row']]=layers(z['mu_edges'],z['mass'])
    multi=np.zeros(n,bool)
    # The multi-peak criterion depends only on separations and masses, so a
    # shared bin origin suffices for the native 0.1-mag grids.
    for idx in np.array_split(np.arange(len(z['row'])),max(1,len(z['row'])//4096)):
        _,_,multi[z['row'][idx]]=summaries(z['mass'][idx],.1*np.arange(z['mass'].shape[1]))
    rows=[]
    for name,eligible in groups(p).items():
        for band,mask in [('all',eligible),('optical',eligible&~p['use_w1']),('infrared',eligible&p['use_w1'])]:
            if not mask.any():
                continue
            w=weight[mask]
            supported=z['supported']&mask
            flag=z['supported'][mask]
            _,block,draw=block_draws(p['sky_block'][mask])
            den=draw@np.bincount(block,w)
            with np.errstate(divide='ignore',invalid='ignore'):
                lo,hi=interval((draw@np.bincount(block,w*flag))/den)
            rows.append(dict(domain=name,input=band,sample_n=int(mask.sum()),supported=int(supported.sum()),
                w1_qualified=int((mask&p['use_w1']).sum()),w1_used=int((supported&p['use_w1']).sum()),
                w1_head_unsupported=int((mask&p['use_w1']&~z['supported']).sum()),ess=ess(w),
                blocks=len(np.unique(block)),design_weight=p['weight'][mask].sum(),standardized_parent=w.sum(),
                standardized_pdf_count=w@flag,support_fraction=np.average(flag,weights=w),support_lo=lo,support_hi=hi,
                width68_median=quantile(width[supported],weight[supported],[.5])[0] if supported.any() else np.nan,
                multimodal=np.average(multi[supported],weights=weight[supported]) if supported.any() else np.nan,
                **{f'pdf_d_{lo:g}_{hi:g}_count':w@layer[mask,i] for i,(lo,hi) in enumerate(zip(DISTANCE_EDGES[:-1],DISTANCE_EDGES[1:]))}))
    pd.DataFrame(rows).to_csv(TAB/'application_coverage.csv',index=False)
    atomic_npz(ROOT/'coverage_standardized_weights.npz',ls_id=p['ls_id'],weight=weight)


if __name__=='__main__':
    require_compute()
    role=sys.argv[1]
    TAB.mkdir(exist_ok=True)
    p=checked(ROOT/f'{role}.npz',doc(ROOT/'inputs.json')[role]['sha256'])
    z=read_predictions(role,p)
    (reference if role=='reference' else coverage)(p,z)
