"""Export one matched comparison table and the data used by the six plates."""
import itertools
import json
import sys

import numpy as np
import pandas as pd

from inputs import AD, OUT, ROLES, w1_mask
from mixed_common import atomic_npz, digest, read, require_compute, save_json, sha
from photdis_advisor_statistics import chosen_refs, compare_pair, evaluate, field_tables, summarize
from photdis_closeout_common import block_draws, ess
from unified_sample_production import histogram_cdf
import truncation

METHODS=('A','B','C')
PAIRS=list(itertools.combinations(METHODS,2))
DEST=OUT/'delivery'


def products(role):
    path=OUT/'inputs'/f'{role}.npz'
    receipt=json.loads(path.with_name('receipt.json').read_text())[role]
    assert sha(path)==receipt['sha256']
    p=read(path)
    assert len(p['ls_id'])==receipt['n'] and (p['TYPE']==b'PSF').all()
    np.testing.assert_array_equal(p['use_w1'],w1_mask(p))
    arms={}
    report=[]
    for m in METHODS:
        f=OUT/'predictions'/f'{role}_{m}.npz'
        assert sha(f)==json.loads(f.with_suffix('.json').read_text())['sha256']
        a=read(f)
        for k in ('ls_id','use_w1'):
            np.testing.assert_array_equal(a[k],p[k])
        assert (np.diff(a['mu'])>=0).all() and np.isfinite(a['mu']).all()
        np.testing.assert_array_equal(a['row'],np.flatnonzero(a['supported']))
        error=float(np.max(abs(a['mass'].sum(1,dtype=float)-1)))
        assert error<2e-7 and (a['mass']>=0).all() and (np.diff(a['mu_edges'])>0).all()
        arms[m]=a
        report.append(dict(method=m,role=role,n=len(p['ls_id']),supported=len(a['row']),w1=int(p['use_w1'].sum()),
                           w1_supported=int((a['supported']&p['use_w1']).sum()),prediction_sha256=sha(f),
                           ids=digest(p['ls_id'][a['row']]),mask=digest(a['use_w1']),max_normalization_error=error))
    return p,arms,report


def field(p,arms):
    offsets=json.loads((AD/'roster/roster_receipt.json').read_text())['reference_offsets']
    refs=chosen_refs(p,offsets)
    refs['gaia_new']=np.c_[p['gaia_mu_new'],p['gaia_sigma_new']]
    stats={}
    cond={}
    weight=p['weight']
    rows=[]
    view=dict(ls_id=p['ls_id'],weight=weight,block=p['sky_block'],use_w1=p['use_w1'])
    _,block,draws=block_draws(p['sky_block'])
    for key in ('gaia','specdis','spdist'):
        view[key]=refs[key][:,0]
    for m,a in arms.items():
        channels,parallax,shells=evaluate(p,a,refs)
        cond[m]=truncation.scores(a,p,parallax[:,0])
        stats[m]=dict(score=channels,parallax=parallax,shells=shells,supported=a['supported'])
        dist=np.full(len(weight),np.nan)
        dist[a['row']]=a['mu'][:,2]
        view[m]=dist
        for key in ('gaia','specdis','spdist','chosen'):
            parent=np.isfinite(refs[key][:,0])
            ok=parent & np.isfinite(channels[key][:,0])
            row=dict(scope='field_native',candidate=m,reference=key,domain='all',requested=int(parent.sum()),
                     common_n=int(ok.sum()),candidate_supported=int(ok.sum()),candidate_support_fraction=ok.sum()/parent.sum(),
                     ids=digest(p['ls_id'][ok]),ess=ess(weight[ok]),blocks=len(np.unique(block[ok])))
            row.update({'candidate_'+k:v for k,v in summarize(channels[key][ok],weight[ok]).items()})
            rows.append(row)
    atomic_npz(DEST/'field_figure_inputs.npz',**view)
    pairs=[(a,b,np.ones(len(weight),bool),'fixed') for a,b in PAIRS]
    aggregate, cells, decisions=field_tables(p,refs,stats,pairs,include_cross=False)
    rows.extend(dict(scope='field_pair',**row) for row in aggregate)
    rows.extend(dict(scope='field_cell',**row) for row in cells if row['global_cell'])
    for a,b in PAIRS:
        decision=next(d for d in decisions if d['contrast']==f'{b}-{a}')
        rows.append(dict(scope='field_gate',base=a,candidate=b,reference='chosen',domain='equal_cell_mean',
                         **{k:v for k,v in decision.items() if k!='distance_guards'}))
        good=arms[a]['supported'] & arms[b]['supported']
        snr=p['gaia_snr_new']
        for name,selector in [('10-20',(snr>=10)&(snr<20)),('>=20',snr>=20)]:
            row,*_=compare_pair(p,stats[a]['score']['gaia_new'],stats[b]['score']['gaia_new'],good,selector,block,draws)
            conditional=truncation.comparison(cond[a],cond[b],good&selector,p,block,draws)
            rows.append(dict(scope='field_pair',base=a,candidate=b,reference='gaia_effective_snr',domain=name,
                             **row,**conditional))
    return rows


def cluster(p,arms):
    view={k:p[k] for k in ('ls_id','system','phase','common_observed_r','mu','scale_common_sigma','use_w1')}
    view.update(gr=p['common_mag0'][:,0]-p['common_mag0'][:,1],Mr=p['common_mag0'][:,1]-p['mu'])
    mu=p['mu']
    n=len(mu)
    w=p['weight']
    ref=dict(cluster=np.c_[mu,p['scale_common_sigma']])
    cached={}
    for m,z in arms.items():
        score,*_=evaluate(p,z,ref,signed=False)
        near=np.full(n,np.nan)
        near[z['row']]=histogram_cdf(z['mu_edges'],z['mass'],10.)
        cached[m]=(score['cluster'],near)
        med=np.full(n,np.nan)
        med[z['row']]=z['mu'][:,2]
        view[m]=med
    atomic_npz(DEST/'cluster_figure_inputs.npz',**view)
    rows=[]
    for system in np.unique(p['system']):
        parent=p['system']==system
        sigma=p['scale_common_sigma'][parent][0]
        r=p['common_observed_r']
        faint=(r>=20)&(r<21)
        domains={'all':parent,'published_lower_MS':parent&faint&(p['phase']=='lower_MS'),
                 '20-21':parent&faint,'r<18':parent&(r<18),'18-20':parent&(r>=18)&(r<20),
                 'r>=21':parent&(r>=21)}
        for domain,qual in domains.items():
            for a,b in [(None,m) for m in METHODS]+PAIRS:
                obs,near=cached[b]
                bs=arms[b]['supported']&qual
                ass=qual if a is None else arms[a]['supported']&qual
                ids=np.flatnonzero(bs&ass)
                row=dict(scope='cluster_native' if a is None else 'cluster_pair',base=a,candidate=b,reference=system,
                    domain=domain,requested=int(qual.sum()),common_n=len(ids),base_supported=int(ass.sum()) if a else None,
                    candidate_supported=int(bs.sum()),candidate_support_fraction=bs.sum()/qual.sum() if qual.any() else np.nan,
                    candidate_w1_supported=int((bs&p['use_w1']).sum()),ids=digest(p['ls_id'][ids]),scale_sigma=sigma)
                if len(ids):
                    row.update({'candidate_'+k:v for k,v in summarize(obs[ids],w[ids]).items()})
                    row['candidate_p_lt1kpc']=float(np.mean(near[ids]))
                    if a:
                        base,base_near=cached[a]
                        row.update({'base_'+k:v for k,v in summarize(base[ids],w[ids]).items()})
                        row['base_p_lt1kpc']=float(np.mean(base_near[ids]))
                    rng=np.random.default_rng(20261203)
                    replicate=[]
                    shared=[]
                    for _ in range(24):
                        ix=rng.choice(ids,(16,len(ids)),replace=True)
                        shift=rng.normal(0,sigma,16)
                        m=np.median(obs[ix,1],axis=1)
                        shared.extend(m-shift)
                        if a:
                            replicate.extend(abs(np.median(base[ix,1],axis=1)-shift)-abs(m-shift))
                    row['candidate_shared_bias_low95'],row['candidate_shared_bias_high95']=np.quantile(shared,[.025,.975])
                    if a:
                        row['abs_bias_gain_low95'],row['abs_bias_gain_high95']=np.quantile(replicate,[.025,.975])
                rows.append(row)
    return rows


def main():
    require_compute()
    DEST.mkdir(exist_ok=True)
    intermediate=OUT/'analysis'
    intermediate.mkdir(exist_ok=True)
    role=sys.argv[1]
    if role in ROLES:
        p,a,receipts=products(role)
        rows=field(p,a) if role.endswith('fields') else cluster(p,a)
        pd.DataFrame(rows).to_csv(intermediate/f'{role}.csv',index=False)
        save_json(intermediate/f'{role}.json',receipts)
        print(role,'comparison complete',flush=True)
    elif role=='merge':
        table=[pd.read_csv(intermediate/f'{k}.csv') for k in ROLES]
        pd.concat(table,ignore_index=True).to_csv(DEST/'comparison.csv',index=False)
        save_json(DEST/'prediction_receipt.json',sum([json.loads((intermediate/f'{k}.json').read_text()) for k in ROLES],[]))
    else:
        raise ValueError(role)


if __name__=='__main__':
    main()
