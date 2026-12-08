"""Recover the frozen reference and probability samples with native W1 eligibility."""
import json
from pathlib import Path
import sys

import numpy as np

from inputs import AD, FROZEN, GAIA, OUT as DEC3, match, supply_missing, w1_mask
from mixed_common import atomic_npz, digest, read, require_compute, save_json, sha, take
from photdis_advisor_models import receipt_read
from photdis.stage1 import galactic, hash_ids

ROOT=DEC3.parent/'science_closeout_20261208'
R_EDGES=np.array([-np.inf,16,18,20,21,22,23])
GR_EDGES=np.array([-np.inf,0,.5,.8,1.4,2,np.inf])
OPT=('flux','flux_ivar','mw_transmission')
IR=('wise_flux','wise_flux_ivar','wise_mw_transmission')


def doc(path):
    return json.loads(path.read_text())


def checked(path,expected):
    assert sha(path)==expected,path
    return read(path)


def use_ir(p):
    return p['q1']&(p['wise_flux'][:,0]*np.sqrt(np.maximum(0,p['wise_flux_ivar'][:,0]))>20)


def field_roster(workers):
    full=checked(FROZEN/'validation/final_roster.npz',doc(FROZEN/'validation/complete.json')['roster'])
    base,_=receipt_read(AD,'fixed_review_fields')
    idx=match(base['ls_id'],full['ls_id'])
    seen=idx>=0
    for k in (*OPT,'common_mag0','identity'):
        np.testing.assert_array_equal(full[k][seen],base[k][idx[seen]])
    print('Reference cached photometry',int(seen.sum()),'new native join',int((~seen).sum()),flush=True)
    other=supply_missing(full['ls_id'][~seen],workers)
    j=match(other['ls_id'],full['ls_id'][~seen])
    assert (j>=0).all()
    for k in IR:
        arr=np.empty((len(idx),base[k].shape[1]),dtype=base[k].dtype)
        arr[seen]=base[k][idx[seen]]
        arr[~seen]=other[k][j]
        full[k]=arr
    flag=np.zeros(len(idx),bool)
    flag[seen]=use_ir(base)[idx[seen]]
    flag[~seen]=w1_mask(other)[j]
    full['use_w1']=flag
    full['weight']=1/full['probability']
    return full


def coverage_roster():
    bright,_=receipt_read(AD,'coverage')
    faint=checked(GAIA/'rosters/faint.npz',doc(GAIA/'freeze.json')['roles']['faint']['sha256'])
    bright['use_w1']=use_ir(bright)
    bright['weight']=bright['coverage_weight']
    faint['use_w1']=faint['w1']
    assert (bright['common_observed_r']<21).all() and (faint['common_observed_r']>=21).all()
    keep=('ls_id','TYPE','identity','north','sky_block','common_observed_r','common_mag0','RA','DEC','use_w1','weight',*OPT,*IR)
    p={k:np.concatenate([bright[k],faint[k]]) for k in keep}
    p['l'],p['b']=galactic(p['RA'],p['DEC'])
    return p


def sample_prior(p):
    """Preassigned strata with reproducible within-cell sampling and known inclusion probabilities."""
    gr=p['common_mag0'][:,0]-p['common_mag0'][:,1]
    bins=np.c_[p['north'],np.digitize(p['common_observed_r'],R_EDGES[1:-1]),
               np.digitize(gr,GR_EDGES[1:-1]),p['use_w1']]
    keys,group,n=np.unique(bins,axis=0,return_inverse=True,return_counts=True)
    target=np.minimum(n,1)
    while target.sum()<1024:
        room=np.flatnonzero(target<n)
        score=np.sqrt(n[room])/(target[room]+1)
        target[room[np.argmax(score)]]+=1
    final=[]
    pilot=[]
    for i in range(len(n)):
        pos=np.flatnonzero(group==i)
        random_key=hash_ids(p['ls_id'][pos].astype('u8')+np.uint64(2026120804))
        members=pos[np.argsort(random_key)[:target[i]]]
        final.extend(members)
        pilot.append(members[0])
    pilot=np.asarray(pilot)
    priority=hash_ids(p['ls_id'][pilot].astype('u8')+np.uint64(2026120806))
    pilot=pilot[np.argsort(priority)[:128]]
    rest=np.setdiff1d(final,pilot)
    extra=hash_ids(p['ls_id'][rest].astype('u8')+np.uint64(2026120805))
    order=np.r_[pilot,rest[np.argsort(extra)]]
    assert len(order)==1024 and len(pilot)<=128
    selected=take(p,order)
    selected['additional_probability']=target[group[order]]/n[group[order]]
    selected['coverage_weight']=selected['weight'].copy()
    selected['weight']/=selected['additional_probability']
    atomic_npz(ROOT/'prior_roster.npz',**selected)
    save_json(ROOT/'prior_design.json',dict(seed=2026120804,n=len(order),pilot=128,
              strata=keys,original_n=n,selected_n=target,roster=sha(ROOT/'prior_roster.npz')))


def main(workers):
    require_compute()
    ROOT.mkdir(exist_ok=True)
    receipt={}
    for role,make in [('reference',lambda:field_roster(workers)),('coverage',coverage_roster)]:
        path=ROOT/f'{role}.npz'
        if path.exists():
            p=read(path)
        else:
            p=make()
            atomic_npz(path,**p)
        assert len(np.unique(p['ls_id']))==len(p['ls_id'])=={'reference':85693,'coverage':275757}[role]
        assert (p['TYPE']==b'PSF').all() and (p['weight']>0).all()
        receipt[role]=dict(n=len(p['ls_id']),sha256=sha(path),ids=digest(p['ls_id']),
                           n_w1=int(p['use_w1'].sum()),weight_sum=float(p['weight'].sum()))
        if role=='coverage' and not (ROOT/'prior_design.json').exists():
            sample_prior(p)
        print(role,receipt[role],flush=True)
    save_json(ROOT/'inputs.json',receipt)


if __name__=='__main__':
    main(int(sys.argv[1]))
