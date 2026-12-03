"""Join the full parent, sparse Gaia index and reserved identities once per sweep."""
import json
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import numpy as np
import fitsio
from project_tiles import OUT, S, PHY, require_compute, atomic_npz, save_json, sha
from photdis_closeout_common import read
from photdis_advisor_roster import native, take, PHOTO
from unified_sample_training_pool import index

GR=np.r_[-np.inf,np.arange(-1,3.51,.05),np.inf]
RED=np.r_[-np.inf,np.arange(11.,23.01,.125),np.inf]


def one(entry):
    path=Path(entry['path'])
    part=path.parent.name
    dest=OUT/'sweeps'/f'{part}.npz'
    if dest.with_suffix('.json').exists():
        receipt=json.loads(dest.with_suffix('.json').read_text())
        assert receipt['input']==entry['sha256'] and sha(dest)==receipt['sha256']
        return
    p=read(path,PHOTO)
    assert (p['TYPE']==b'PSF').all() and len(p['ls_id'])==entry['counts']['sample']
    g=index(GAIA['ls_id'],p['ls_id'])
    reserved=index(RESERVED,p['ls_id'])>=0
    sn=p['flux']*np.sqrt(p['flux_ivar'])
    good=(sn>20).all(1)
    use=(g>=0)|reserved
    m=p['common_mag0']; gr=m[:,0]-m[:,1]; r=p['common_observed_r']
    h={}
    for label,sel in [('parent',np.ones(len(g),bool)),('id',p['source_id']>0),('opt',good)]:
        h['cmd_'+label]=np.histogram2d(gr[sel],r[sel],bins=(GR,RED))[0].astype('i4')
    count=dict(parent=len(g),id=int((p['source_id']>0).sum()),non_psf=0,missing_type=0)
    running=np.ones(len(g),bool)
    for i,band in enumerate('grz'):
        valid=sn[:,i]>20
        count['fail_'+band]=int((~valid).sum())
        running &=valid
        count['after_'+band]=int(running.sum())
    q=take(p,use)
    j=g[use]
    found=j>=0
    for key,v in GAIA.items():
        if key in ('ls_id','source_id'):
            continue
        q[key]=np.full(len(j),False if v.dtype.kind=='b' else -1 if v.dtype.kind=='i' else np.nan,v.dtype)
        q[key][found]=v[j[found]]
    np.testing.assert_array_equal(q['source_id'][found],GAIA['source_id'][j[found]])
    q['candidate']=found
    q['optical20']=good[use]
    q['reserved']=reserved[use]
    q['role']=q['sky_role'].astype('u1')
    q['historical_fit']=np.zeros(len(j),bool)
    exact=np.zeros(len(g),bool)
    if part in REG:
        reg=read(REG[part],('ls_id','reference_role','history_training_or_calibration','candidate_gaia'))
        i=np.argsort(reg['ls_id'])
        jall=index(reg['ls_id'][i],p['ls_id'])
        valid=jall>=0
        exact[valid]=reg['candidate_gaia'][i[jall[valid]]]
    h['cmd_exact']=np.histogram2d(gr[exact],r[exact],bins=(GR,RED))[0].astype('i4')
    count['exact_gaia']=int(exact.sum())
    if found.any():
        assert exact[use][found].all()
        idx=index(reg['ls_id'][i],q['ls_id'][found])
        assert (idx>=0).all()
        q['role'][found]=reg['reference_role'][i[idx]]
        q['historical_fit'][found]=reg['history_training_or_calibration'][i[idx]]
    if len(j):
        meta=json.loads((S/'native'/part/'complete.json').read_text())
        source=meta.get('binding',meta)['source']['path']
        q['partition']=np.full(len(j),part)
        native(source,q)
        with fitsio.FITS(source) as f:
            names={n.upper():n for n in f[1].get_colnames()}
            q['ls_epoch']=np.full(len(j),np.nan)
            need=found & ~q['position_ok']
            # A confirmed Gaia ID per sweep supplies a comparison epoch.
            confirmed=np.flatnonzero(found & q['position_ok'])
            if len(confirmed): need[confirmed[0]]=True
            if 'REF_EPOCH' in names and need.any():
                q['ls_epoch'][need]=f[1].read_column(names['REF_EPOCH'],rows=q['row'][need])
        q['w1']=q['q1'] & (q['wise_snr'][:,0]>20)
        del q['partition']
    else:
        q.update(w1=np.empty(0,bool),ls_epoch=np.empty(0))
    atomic_npz(dest,**q,**h)
    save_json(dest.with_suffix('.json'),dict(partition=part,input=entry['sha256'],sha256=sha(dest),**count))


def run(workers):
    global GAIA,RESERVED,REG
    require_compute()
    assert sha(OUT/'gaia_index.npz')==json.loads((OUT/'gaia_index.json').read_text())['sha256']
    GAIA=read(OUT/'gaia_index.npz')
    reserved=[]
    for f in sorted((PHY/'rosters').glob('*.npz')):
        data=read(f,('ls_id','TYPE'))
        assert (data['TYPE']==b'PSF').all()
        reserved.append(data['ls_id'])
    member=read(S/'systems/members.npz',('ls_id','TYPE'))
    assert (member['TYPE']==b'PSF').all()
    reserved.append(member['ls_id'])
    RESERVED=np.unique(np.concatenate(reserved))
    entries=[e for e in json.loads((S/'sample/partitions.json').read_text()) if e['counts']['sample']]
    REG={Path(e['path']).stem:e['path'] for e in json.loads((S/'training/registry.json').read_text())}
    (OUT/'sweeps').mkdir(exist_ok=True)
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for i,_ in enumerate(pool.map(one,entries)):
            if i%100==0: print(i,len(entries),flush=True)
    save_json(OUT/'sweeps.json',dict(parts=len(entries),parent=sum(x['counts']['sample'] for x in entries),
              inputs={k:sha(S/k) for k in ('sample/partitions.json','training/registry.json')},
              index=sha(OUT/'gaia_index.json')))


if __name__=='__main__':
    run(int(os.environ.get('GAIA_WORKERS','4')))
