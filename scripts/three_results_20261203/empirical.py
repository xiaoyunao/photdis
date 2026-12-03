"""Fit the two mixed-reference colour heads and assemble fixed Gaussian-free PDFs."""
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
import sys
import time

import joblib
import numpy as np

from inputs import GAIA, OLD, OUT, FROZEN, ROLES, match, optical20, w1_mask
from mixed_common import atomic_npz, digest, read, require_compute, save_json, sha, take
from photdis.baseline_v0 import HistogramQRF, ADVISOR_FEATURES
from photdis.unified_qrf import forecast
from photdis_advisor_models import inputs, ir_input
from unified_sample_model import model_inputs


def doc(path):
    return json.loads(path.read_text())


def fit_a(workers):
    path=OUT/'inputs/representative.npz'
    assert sha(path)==doc(path.with_name('receipt.json'))['training']['sha256']
    p=read(path)
    assert np.array_equal(p['optical20'],optical20(p)) and np.array_equal(p['use_w1'],w1_mask(p))
    models=OUT/'models'
    models.mkdir(exist_ok=True)
    for name,selected,schema in [('A_grz',p['optical20'],'adjacent_colors'),
                                 ('A_grzW1',p['optical20']&p['use_w1'],'C1')]:
        dest=models/f'{name}.joblib'
        stamp=dest.with_suffix('.json')
        if stamp.exists():
            assert doc(stamp)['model_sha256']==sha(dest) and doc(stamp)['input']==sha(path)
            continue
        q=take(p,selected)
        reference = FROZEN/'model/representative.joblib'
        if selected.all() and name=='A_grz':
            dest.symlink_to(reference)
            model=joblib.load(reference,mmap_mode='r')
            np.testing.assert_array_equal(model.training_LSID,q['ls_id'])
            np.testing.assert_array_equal(model.training_identity,q['identity'])
            fit=False
        else:
            start=time.monotonic()
            model=HistogramQRF(2 if name=='A_grz' else 3,seed=20261127,feature_schema=schema)
            model.forest.n_jobs=workers
            mags=inputs(schema,q['common_mag0'],q)
            model.fit(mags,q['common_mag0'][:,0]-q['label_mu'],q['class_label'],sample_weight=q['reference_weight'])
            model.training_identity=q['identity']
            model.training_LSID=q['ls_id']
            model.forest.n_jobs=1
            tmp=dest.with_suffix('.tmp')
            joblib.dump(model,tmp)
            tmp.replace(dest)
            fit=True
            print(name,'fit seconds',time.monotonic()-start,'training',len(mags),flush=True)
        save_json(stamp,dict(name=name,fitted=fit,n=len(q['ls_id']),identity=digest(q['identity']),
                            weights=digest(q['reference_weight']),input=sha(path),model_sha256=sha(dest),
                            parameters=model.forest.get_params(),schema=schema))


def bind_c():
    freeze=doc(GAIA/'freeze.json')
    path=GAIA/'rosters/training.npz'
    assert sha(path)==freeze['training']['sha256']
    p=read(path,['ls_id','identity','TYPE','flux','flux_ivar','snr_parallax','w1','wise_flux','wise_flux_ivar'])
    assert (p['TYPE']==b'PSF').all() and optical20(p).all() and (p['snr_parallax']>=10).all()
    assert (p['wise_flux'][p['w1'],0]*np.sqrt(p['wise_flux_ivar'][p['w1'],0])>20).all()
    assert len(np.unique(p['ls_id']))==len(np.unique(p['identity']))==6493337
    for role in ROLES:
        q=read(OUT/'inputs'/f'{role}.npz',['ls_id','identity'])
        assert all(not np.intersect1d(p[k],q[k]).size for k in q),role
    for name,n,selected in [('Gaia-CM10',6493337,np.ones(len(p['ls_id']),bool)),
                             ('Gaia-W1CM10',5919856,p['w1'])]:
        target=GAIA/'models'/f'{name}.json'
        m=doc(target)
        assert m['freeze']==sha(GAIA/'freeze.json') and m['training_n']==n and m['unit_weight']
        assert m['LSID_sha256']==digest(p['ls_id'][selected]) and m['identity_sha256']==digest(p['identity'][selected])
        assert sha(target.with_suffix('.joblib'))==m['model_sha256']
    print('Bound both Gaia-only model files to their full independent training pools',flush=True)


def run_chunk(idx):
    model,p,transform=STATE
    q=take(p,idx)
    bands=ir_input(model.feature_schema,q)
    z=forecast(model,q['flux'],q['flux_ivar'],q['mw_transmission'],q['identity'],q['north'],
               *transform,draws=128,wise=bands)
    return idx[z['rows']],z


def cache_c(role,name,p,selected):
    if role.endswith('fields') or name=='Gaia-W1CM10':
        path=GAIA/'predictions'/role/f'{name}.npz'
        c=read(path)
        assert sha(path)==doc(path.with_suffix('.json'))['sha256']
        pos=match(p['ls_id'],c['ls_id'])
        assert (pos>=0).all()
        if name.endswith('W1CM10'):
            np.testing.assert_array_equal(c['asked'],p['use_w1'][pos])
        rows=pos[c['row']]
    else:
        path=OLD/'cluster/Gaia-CM10.npz'
        assert sha(path)==doc(path.with_suffix('.json'))['sha256']
        c=read(path)
        pos=np.flatnonzero((p['common_observed_r']<21))
        rows=c['row']
    keep=selected[rows]
    return [(rows[keep],{k:c[k][keep] for k in ('mu','mass','mu_edges')})], selected & ~np.isin(np.arange(len(selected)),pos)


def assemble(p,outputs):
    outputs=[(i,z) for i,z in outputs if len(i)]
    rows=np.concatenate([i for i,z in outputs]); order=np.argsort(rows)
    assert len(np.unique(rows))==len(rows)
    results=dict(row=rows[order],supported=np.isin(np.arange(len(p['ls_id'])),rows))
    results['mu']=np.concatenate([z['mu'] for i,z in outputs])[order]
    width=max(z['mass'].shape[1] for i,z in outputs)
    mass=[];edges=[]
    for i,z in outputs:
        m,e=z['mass'],z['mu_edges']
        extra=width-m.shape[1]
        mass.append(np.pad(m,((0,0),(0,extra))))
        edges.append(np.column_stack((e,e[:,-1:]+np.diff(e[:,-2:])*np.arange(1,extra+1))))
    results['mass']=np.concatenate(mass)[order]
    results['mu_edges']=np.concatenate(edges)[order]
    return results


def predict(kind,workers):
    global STATE
    root=OUT/'predictions'
    root.mkdir(exist_ok=True)
    transform=model_inputs()[0]
    data={role:read(OUT/'inputs'/f'{role}.npz') for role in ROLES}
    results={role:[] for role in ROLES}
    for wise in (False,True):
        name=('Gaia-W1CM10' if wise else 'Gaia-CM10') if kind=='C' else ('A_grzW1' if wise else 'A_grz')
        path=(GAIA if kind=='C' else OUT)/'models'/f'{name}.joblib'
        receipts={}
        for role,p in data.items():
            selected=p['use_w1']==wise
            if kind=='C':
                cached,missing=cache_c(role,name,p,selected)
                results[role].extend(cached)
            else:
                missing=selected
            receipts[role]=np.flatnonzero(missing)
        if not any(len(idx) for idx in receipts.values()):
            continue
        model=joblib.load(path,mmap_mode='r')
        for role,p in data.items():
            idx=receipts[role]
            if not len(idx):
                continue
            STATE=(model,p,transform)
            with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as executor:
                results[role].extend(executor.map(run_chunk,[idx[j:j+512] for j in range(0,len(idx),512)]))
            print(kind,role,name,'recomputed',len(idx),flush=True)
        STATE=None
        del model
    for role,p in data.items():
        z=assemble(p,results[role])
        np.testing.assert_allclose(z['mass'].sum(1,dtype=float),1,atol=2e-7)
        dest=root/f'{role}_{kind}.npz'
        atomic_npz(dest,ls_id=p['ls_id'],use_w1=p['use_w1'],**z)
        save_json(dest.with_suffix('.json'),dict(sha256=sha(dest),n=len(p['ls_id']),
                 supported=int(z['supported'].sum()),w1_supported=int((p['use_w1']&z['supported']).sum())))


if __name__=='__main__':
    require_compute()
    stage=sys.argv[1]
    if stage=='fit':
        fit_a(int(sys.argv[2]))
    elif stage=='bind':
        bind_c()
    else:
        predict(stage,int(sys.argv[2]))
