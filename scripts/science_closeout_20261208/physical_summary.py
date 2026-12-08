"""Summarize paired physical validation and the independent probability sample."""
import sys

import numpy as np
import pandas as pd

from inputs import AD, PHY
from mixed_common import atomic_npz, read, require_compute, save_json, sha
from photdis_advisor_statistics import chosen_refs, evaluate, phase_group
from photdis_closeout_common import block_draws, ess, interval, quantile
from prepare import DEC3, ROOT, R_EDGES, GR_EDGES, checked, doc
from prior_response import SCENARIOS, scenarios
from unified_sample_production import histogram_cdf
from validation import calibrated_weights, axes, cut_labels, distance_pit, signed_selection

TAB=ROOT/'tables'


def graph_weights(w,stack):
    out=np.asarray(w*stack,dtype=float)
    return out,out.sum(axis=1)


def median_replicates(x,w):
    order=np.argsort(x)
    m=w[:,order]
    q=m.cumsum(axis=1)>.5*m.sum(axis=1,keepdims=True)
    return x[order][np.argmax(q,axis=1)]


def paired_rows(p,ar,ref,is_cluster):
    n=len(p['ls_id'])
    coverage={}
    stats={}
    layer={}
    lohi={}
    if not is_cluster:
        offsets=doc(AD/'roster/roster_receipt.json')['reference_offsets']
        refs=chosen_refs(p,offsets)
    else:
        refs={'cluster':ref}
    for name,z in ar.items():
        m,par,_=evaluate(p,z,refs,signed=not is_cluster)
        if is_cluster:
            stats[name]=m['cluster']
            coverage[name]=distance_pit(z,ref,n)
        else:
            stats[name]=m['chosen'].copy()
            _,conditional=signed_selection(p,z,par)
            stats[name][:,0]=np.where(p['chosen']==0,conditional[:,0],stats[name][:,0])
            s=distance_pit(z,refs['chosen'],n)
            coverage[name]=np.where(p['chosen']==0,conditional[:,1],s)
        lohi[name]=np.full((n,2),np.nan)
        lohi[name][z['row']]=z['mu'][:,[1,3]]
        layer[name]=np.full((n,2),np.nan)
        layer[name][z['row']]=np.column_stack((
            histogram_cdf(z['mu_edges'],z['mass'],10.),
            1-histogram_cdf(z['mu_edges'],z['mass'],10+5*np.log10(5))))
    a,b=stats['A'],stats['B']
    if is_cluster:
        r=p['common_observed_r']
        groups={s:(p['system']==s)&(p['phase']=='lower_MS')&(r>=20)&(r<21) for s in np.unique(p['system'])}
    else:
        pop=phase_group(p)
        groups={'ordinary dwarfs':pop==0,'metal-poor dwarfs':pop==1,'giants':pop==3,
                'giants at 5–10 kpc':(pop==3)&(ref[:,0]>=10+5*np.log10(5))&(ref[:,0]<15),
                'all reference stars':p['chosen']>=0}
    ledger=[]
    for label,mask in groups.items():
        ranges=[('cluster',mask)] if is_cluster else [('chosen',mask)]+[
            (refname,mask&(p['chosen']==code)) for code,refname in enumerate(('gaia','specdis','spdist'))]
        for refname,selection in ranges:
            ids=np.flatnonzero(selection&np.isfinite(a[:,0]+b[:,0])&np.isfinite(coverage['A']+coverage['B']))
            if not len(ids):
                continue
            w=p['weight'][ids]
            ar0,ar1=a[ids],b[ids]
            r0=ref[ids,0]
            if is_cluster:
                rng=np.random.default_rng(2026120807)
                ii=rng.integers(0,len(ids),(384,len(ids)))
                draw=np.zeros((384,len(ids)))
                np.add.at(draw,(np.arange(384)[:,None],ii),1)
                shared=rng.normal(0,p['scale_common_sigma'][ids][0],384)
                blocks=1
            else:
                _,block,count=block_draws(p['sky_block'][ids])
                draw=count[:,block]
                shared=np.zeros(len(draw))
                blocks=len(np.unique(block))
            wd,tot=graph_weights(w,draw)
            row=dict(domain=label,reference=refname,parent=int(selection.sum()),n=len(ids),ess=ess(w),blocks=blocks,
                     A_supported=int((selection&ar['A']['supported']).sum()),B_supported=int((selection&ar['B']['supported']).sum()))
            for name,s in [('A',ar0),('B',ar1)]:
                err=s[:,1]
                u=coverage[name][ids]
                width=s[:,5]
                flags=(u>=.16)&(u<=.84)
                low,high=lohi[name][ids].T
                pert=r0[None,:]+shared[:,None]
                stats_map={'bias':(quantile(err,w,[.5])[0],median_replicates(err,wd)-shared),
                  'tail':(np.average(abs(err)>1,weights=w),np.sum(wd*(abs(err[None,:]-shared[:,None])>1),axis=1)/tot),
                  'width68':(quantile(width,w,[.5])[0],median_replicates(width,wd)),
                  'center68':(np.average(s[:,3],weights=w),np.sum(wd*((pert>=low)&(pert<=high)),axis=1)/tot),
                  'observed68':(np.average(flags,weights=w),(wd@flags)/tot)}
                for what,(value,values) in stats_map.items():
                    row[name+'_'+what]=value
                    row[name+'_'+what+'_lo'],row[name+'_'+what+'_hi']=interval(values)
                row[name+'_ref_error_inside68']=np.average(s[:,8],weights=w)
                row[name+'_ref_window']=np.average(s[:,7],weights=w)
                row[name+'_prob_near'],row[name+'_prob_far']=np.average(layer[name][ids],axis=0,weights=w)
                row[name+'_score']=np.average(s[:,0],weights=w)
            difference=ar1[:,0]-ar0[:,0]
            row['score_gain']=np.average(difference,weights=w)
            row['score_gain_lo'],row['score_gain_hi']=interval((wd@difference)/tot)
            ledger.append(row)
    return ledger


def validation():
    ledger=[]
    for role in ('fixed_review_fields','fixed_review_clusters'):
        source=DEC3/'inputs'/f'{role}.npz'
        p=checked(source,doc(DEC3/'inputs/receipt.json')[role]['sha256'])
        ar={}
        for method in ('A','B'):
            path=DEC3/'predictions'/f'{role}_{method}.npz'
            ar[method]=checked(path,doc(path.with_suffix('.json'))['sha256'])
            np.testing.assert_array_equal(ar[method]['ls_id'],p['ls_id'])
            np.testing.assert_array_equal(ar[method]['use_w1'],p['use_w1'])
        cluster=role.endswith('clusters')
        if cluster:
            ref=np.c_[p['mu'],p['scale_common_sigma']]
        else:
            ref=np.c_[p['label_mu'],p['label_sigma_mu']]
        ledger.extend(paired_rows(p,ar,ref,cluster))
    pd.DataFrame(ledger).to_csv(TAB/'physical_paired.csv',index=False)


def sensitivity():
    p=checked(ROOT/'prior_roster.npz',doc(ROOT/'prior_design.json')['roster'])
    cover=read(ROOT/'coverage.npz',('ls_id','north','common_observed_r','common_mag0','weight'))
    from inputs import match
    j=match(cover['ls_id'],p['ls_id'])
    assert (j>=0).all()
    w=calibrated_weights(cover)[j]/p['additional_probability']
    root=ROOT/'prior_integrals'
    rec=doc(root/'complete.json')
    parts=[checked(root/f"{c['ordinal']:04}.npz",c['sha256']) for c in rec['parts']]
    np.testing.assert_array_equal(np.concatenate([q['ls_id'] for q in parts]),p['ls_id'])
    distribution=np.stack([scenarios(row.astype(float)) for q in parts for row in q['joint']])
    edges=parts[0]['edges']
    total=distribution.sum(axis=2)
    bmass=distribution.sum(axis=3)
    m=np.empty((len(w),4,3))
    far=np.empty((len(w),4))
    branch_location=np.full((len(w),4,3),np.nan)
    for i in range(len(w)):
        for s in range(4):
            cdf=np.r_[0,total[i,s].cumsum()]
            m[i,s]=np.interp([.16,.5,.84],cdf,edges)
            far[i,s]=1-np.interp(10+5*np.log10(5),edges,cdf)
            for g in range(3):
                if bmass[i,s,g]>1e-12:
                    branch_location[i,s,g]=np.interp(.5,np.r_[0,distribution[i,s,g].cumsum()]/bmass[i,s,g],edges)
    sm=np.max(abs(m[:,1:,1]-m[:,:1,1]),axis=1)
    sf=np.max(abs(far[:,1:]-far[:,:1]),axis=1)
    sensitive=(sm>=.5)|(sf>=.20)
    width=m[:,:,2]-m[:,:,0]
    gr=p['common_mag0'][:,0]-p['common_mag0'][:,1]
    cols=dict(ls_id=p['ls_id'],block=p['sky_block'],north=p['north'],r=p['common_observed_r'],gr=gr,
              use_w1=p['use_w1'],source_weight=p['coverage_weight'],p_stage2=p['additional_probability'],weight=w,
              S_mu=sm,S_5=sf,sensitive=sensitive)
    for s,name in enumerate(SCENARIOS):
        cols.update({name+'_mu50':m[:,s,1],name+'_width68':width[:,s],name+'_far':far[:,s]})
        for g,tag in enumerate(['high_gravity','low_gravity','intermediate']):
            cols[name+'_prob_'+tag]=bmass[:,s,g]
            cols[name+'_mu50_'+tag]=branch_location[:,s,g]
    pd.DataFrame(cols).to_csv(TAB/'prior_source_response.csv.gz',index=False)
    rb,cb=axes(p)
    _,block,draw=block_draws(p['sky_block'])
    records=[]
    def summarize(label,mask):
        if not mask.any():
            return
        ww=w[mask]
        by_w=np.bincount(block[mask],ww,minlength=draw.shape[1])
        by_hit=np.bincount(block[mask],ww*sensitive[mask],minlength=draw.shape[1])
        n_eff=ess(ww)
        nb=len(np.unique(block[mask]))
        denom=draw@by_w
        with np.errstate(divide='ignore',invalid='ignore'):
            lo,hi=interval((draw@by_hit)[denom>0]/denom[denom>0])
        records.append(dict(domain=label,n=mask.sum(),ess=n_eff,blocks=nb,low_statistics=n_eff<20 or nb<3,
                            weight=ww.sum(),fraction=np.average(sensitive[mask],weights=ww),lo=lo,hi=hi,
                            S_mu_median=quantile(sm[mask],ww,[.5])[0],S_5_median=quantile(sf[mask],ww,[.5])[0]))
    summarize('all',np.ones(len(w),bool))
    for name,mask in [('north',p['north']),('south',~p['north']),('optical',~p['use_w1']),('infrared',p['use_w1'])]:
        summarize(name,mask)
    for i,l in enumerate(cut_labels(R_EDGES)):
        summarize('r'+l,rb==i)
        for j,k in enumerate(cut_labels(GR_EDGES)):
            summarize(f'{i}/{j}',(rb==i)&(cb==j))
    pd.DataFrame(records).to_csv(TAB/'prior_strata.csv',index=False)
    # The two fixed observable regions show the strongest low-gravity
    # probability transfer, followed by the lowest LS ID on exact ties.
    score=np.max(abs(bmass[:,1:,1]-bmass[:,:1,1]),axis=1)
    chosen=[]
    for group in (gr<.8,gr>=.8):
        idx=np.flatnonzero(group&sensitive)
        if len(idx):
            chosen.append(idx[np.lexsort((p['ls_id'][idx],-score[idx]))[0]])
    idx=np.asarray(chosen,int)
    atomic_npz(TAB/'prior_examples.npz',ls_id=p['ls_id'][idx],r=p['common_observed_r'][idx],gr=gr[idx],
               use_w1=p['use_w1'][idx],edges=edges,pdf=total[idx],branch=bmass[idx])
    save_json(TAB/'prior_sensitivity_receipt.json',dict(n=len(w),w1=int(p['use_w1'].sum()),
        figure_rule='split at g-r=0.8; within each group maximize low-gravity transfer over the sensitive sources',
        example_ids=p['ls_id'][idx],prior_roster=sha(ROOT/'prior_roster.npz'),p0_replay=rec['p0_l1']))


def aggregate():
    p=pd.read_csv(TAB/'prior_source_response.csv.gz')
    records=[]
    strata=[]
    for domain,mask in [('all',p.r<23),('21 <= r < 23',(p.r>=21)&(p.r<23))]:
        q=p.loc[mask]
        w=q.weight.to_numpy()
        _,block,draw=block_draws(q.block.to_numpy())
        den=draw@np.bincount(block,w)
        def binary(flag):
            freq=np.average(flag,weights=w)
            with np.errstate(divide='ignore',invalid='ignore'):
                low,high=interval((draw@np.bincount(block,w*flag))/den)
            return freq,low,high
        combined=binary(q.sensitive.to_numpy())
        strata.append(dict(domain=domain,n=len(q),ess=ess(w),blocks=len(np.unique(block)),
                         fraction=combined[0],lo=combined[1],hi=combined[2]))
        for name in SCENARIOS:
            dmu=(q[name+'_mu50']-q.P0_mu50).to_numpy()
            dfar=(q[name+'_far']-q.P0_far).to_numpy()
            dbranch=(q[name+'_prob_low_gravity']-q.P0_prob_low_gravity).to_numpy()
            f,lo,hi=binary((abs(dmu)>=.5)|(abs(dfar)>=.2))
            records.append(dict(domain=domain,scenario=name,n=len(q),ess=ess(w),sensitive=f,lo=lo,hi=hi,
                                median_delta_mu=quantile(dmu,w,[.5])[0],
                                median_abs_delta_mu=quantile(abs(dmu),w,[.5])[0],
                                median_abs_delta_far=quantile(abs(dfar),w,[.5])[0],
                                median_width68=quantile(q[name+'_width68'].to_numpy(),w,[.5])[0],
                                mean_low_gravity=np.average(q[name+'_prob_low_gravity'],weights=w),
                                mean_abs_delta_low_gravity=np.average(abs(dbranch),weights=w)))
    pd.DataFrame(records).to_csv(TAB/'prior_scenarios.csv',index=False)
    pd.DataFrame(strata).to_csv(TAB/'prior_overall_and_faint.csv',index=False)


if __name__=='__main__':
    require_compute()
    TAB.mkdir(exist_ok=True)
    mode=sys.argv[1]
    if mode=='aggregate':
        aggregate()
    elif mode=='paired':
        validation()
    else:
        sensitivity()
        aggregate()
