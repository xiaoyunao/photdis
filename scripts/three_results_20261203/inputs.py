"""Bind the fixed parent rosters and construct a shared infrared quality flag."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from mixed_common import GAIA, PHY, atomic_npz, digest, read, require_compute, save_json, sha, take
from photdis_advisor_models import receipt_read
from photdis_advisor_roster import native, quality
from photdis_closeout_common import FROZEN, verified_input
from photdis.stage1 import galactic

DATA = GAIA.parent
OUT = DATA/'three_results_20261203'
OLD = DATA/'final_method_decision_20261203'
AD = DATA/'advisor_comparison_20261201'
ROLES = ('fixed_review_fields', 'fixed_review_clusters')
WISE = ('wise_flux','wise_flux_ivar','wise_mw_transmission','wise_nobs','wise_wisemask','wise_fracflux')
OPT = ('flux','flux_ivar','mw_transmission')
KEYS = (*OPT,*WISE)


def w1_mask(p):
    flux,ivar,trans,nobs,mask,frac = (p[key][:,0] for key in WISE)
    return quality(flux,ivar,trans,nobs,mask,frac) & (flux*np.sqrt(np.maximum(0,ivar))>20)


def optical20(p):
    flux,ivar = (p[key] for key in OPT[:2])
    return ((np.isfinite(flux)&np.isfinite(ivar)&(ivar>0)&(flux*np.sqrt(np.maximum(0,ivar))>20)).all(axis=1))


def match(parent, target):
    order=np.argsort(parent)
    keys=parent[order]
    at=np.searchsorted(keys,target)
    ok=(at<len(keys)) & (keys[np.minimum(at,len(keys)-1)]==target)
    return np.where(ok,order[np.minimum(at,len(keys)-1)],-1)


def enrich(p):
    """Read missing native quantities directly from the frozen sweep rows."""
    if all(k in p for k in WISE):
        return p
    blobs = []
    positions = []
    for name in np.unique(p['partition']):
        ix=np.flatnonzero(p['partition']==name)
        q=take(p,ix)
        if 'row' not in q:
            sample=read(FROZEN/'sample/partitions'/name/'sources.npz',['row','ls_id','MASKBITS'])
            j=q['photo_row']
            np.testing.assert_array_equal(sample['ls_id'][j],q['ls_id'])
            q['row']=sample['row'][j]
            q['MASKBITS']=sample['MASKBITS'][j]
        meta=json.loads((FROZEN/'native'/name/'complete.json').read_text())
        pth=meta.get('binding',meta)['source']['path']
        blobs.append(native(pth,q))
        positions.extend(ix)
    sort=np.argsort(positions)
    for k in WISE:
        p[k]=np.concatenate([q[k] for q in blobs])[sort]
    return p


def supply_missing(ids,workers):
    if not len(ids):
        return {}
    partitions=FROZEN/'sample/partitions.json'
    sample_complete=partitions.with_name('complete.json')
    entries=json.loads(verified_input(partitions,sample_complete,json.loads(sample_complete.read_text())['partitions_sha256']).read_text())
    def part(item):
        if not item['counts']['sample']:
            return None
        path=Path(item['path'])
        ls=read(path,['ls_id'])['ls_id']
        i=np.flatnonzero(np.isin(ls,ids))
        if not len(i):
            return None
        q=take(read(verified_input(path,partitions,item['sha256']),['ls_id','source_id','MASKBITS','row',*OPT]),i)
        q['partition']=np.full(len(i),path.parent.name)
        return enrich(q)
    with ThreadPoolExecutor(workers) as executor:
        pieces=[x for x in executor.map(part,entries) if x is not None]
    return {k:np.concatenate([p[k] for p in pieces]) for k in ('ls_id',*KEYS)}


def write_inputs(workers):
    require_compute()
    root=OUT/'inputs'
    root.mkdir(parents=True,exist_ok=True)
    record={}
    for role in ROLES:
        if role.endswith('fields'):
            path=GAIA/'rosters'/f'{role}.npz'
            assert sha(path)==json.loads((GAIA/'freeze.json').read_text())['roles'][role]['sha256']
            p=read(path)
            parent,_=receipt_read(AD,role)
            idx=p['original_row']
            np.testing.assert_array_equal(parent['ls_id'][idx],p['ls_id'])
            for k in WISE:
                p[k]=parent[k][idx]
        else:
            path=OLD/'cluster/roster.npz'
            valid=json.loads((OLD/'tables/prediction_validation.json').read_text())
            assert sha(path)==valid['roster']
            p=enrich(read(path))
        assert (p['TYPE']==b'PSF').all()
        assert len(np.unique(p['ls_id']))==len(p['ls_id'])==len(np.unique(p['identity']))
        p['use_w1']=w1_mask(p)
        if 'w1' in p:
            np.testing.assert_array_equal(p['use_w1'],p['w1'])
        if 'l' not in p:
            p['l'],p['b']=galactic(p['RA'],p['DEC'])
        q=root/f'{role}.npz'
        atomic_npz(q,**p)
        record[role]=dict(n=len(p['ls_id']),source=sha(path),sha256=sha(q),ids=digest(p['ls_id']),
                          use_w1_digest=digest(p['use_w1']),n_w1=int(p['use_w1'].sum()))
        print(role,record[role],flush=True)
    path=FROZEN/'training/representative.npz'
    training=json.loads((FROZEN/'training/complete.json').read_text())['training']['representative']
    assert sha(path)==training['sha256']
    p=read(path)
    historical,_=receipt_read(AD,'training')
    idx=match(historical['ls_id'],p['ls_id'])
    seen=idx>=0
    print('Representative training match',int(seen.sum()),'need native recovery',int((~seen).sum()),flush=True)
    new=supply_missing(p['ls_id'][~seen],workers)
    if not seen.all():
        ii=match(new['ls_id'],p['ls_id'][~seen]);assert (ii>=0).all()
    for k in KEYS:
        arr=np.empty((len(idx),historical[k].shape[1]),historical[k].dtype)
        arr[seen]=historical[k][idx[seen]]
        if not seen.all():
            arr[~seen]=new[k][ii]
        p[k]=arr
    np.testing.assert_allclose(p['reference_weight'],1/p['inclusion_probability'])
    assert (p['TYPE']==b'PSF').all() and len(np.unique(p['identity']))==len(p['ls_id'])
    p['optical20']=optical20(p)
    p['use_w1']=w1_mask(p)
    for role in ROLES:
        target=read(root/f'{role}.npz',['ls_id','identity'])
        assert all(not np.intersect1d(target[k],p[k]).size for k in target),role
    out=root/'representative.npz'
    atomic_npz(out,**p)
    record['training']=dict(source=sha(path),sha256=sha(out),n=len(idx),native_recovered=int((~seen).sum()),
                           counts={key:np.bincount(p['label_source'][m],minlength=3)
                                   for key,m in [('original',np.ones(len(idx),bool)),('optical',p['optical20']),('infrared',p['optical20']&p['use_w1'])]})
    save_json(root/'receipt.json',record)
    print(record['training'],flush=True)


if __name__=='__main__':
    write_inputs(int(sys.argv[1]))
