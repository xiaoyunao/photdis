"""Fit one frozen all-eligible Gaia forest; evaluate the same fixed role identities."""
import argparse
import json
import os
import resource
import time
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from multiprocessing import get_context
from pathlib import Path
import joblib
import numpy as np
from sklearn.neighbors import NearestNeighbors
from photdis.baseline_v0 import ADVISOR_FEATURES,HistogramQRF
from photdis.unified_qrf import forecast
from photdis.unified_photometry import magnitudes,to_common
from photdis_advisor_models import inputs,ir_input
from photdis_advisor_roster import take
from photdis_closeout_common import read
from project_tiles import OUT,require_compute,atomic_npz,save_json,sha
from unified_sample_model import model_inputs

CONFIG=Path(__file__).with_name('gaia_only_comparison_20261203.json')
if not CONFIG.is_file():
    CONFIG=Path(__file__).resolve().parents[2]/'configs'/CONFIG.name
CFG=json.loads(CONFIG.read_text())


def digest(values):
    return sha256(np.ascontiguousarray(values).view('u1')).hexdigest()


def colour_tree(mags):
    colour=-np.diff(mags[:,:3],axis=1)
    mean=colour.mean(0);scale=colour.std(0);scale[scale<1e-8]=1.
    normal=(colour-mean)/scale
    tree=NearestNeighbors(n_neighbors=11,n_jobs=1).fit(normal)
    d=np.concatenate([tree.kneighbors(z)[0][:,-1] for z in np.array_split(normal,1+len(normal)//32768)])
    return tree,mean,scale,float(np.percentile(d,99)),colour.min(0),colour.max(0)


def fit(name,workers):
    require_compute()
    root=OUT/'models';root.mkdir(exist_ok=True)
    dest=root/f'{name}.joblib'; rec=dest.with_suffix('.json')
    freeze=json.loads((OUT/'freeze.json').read_text())
    if rec.exists():
        record=json.loads(rec.read_text())
        assert record['freeze']==sha(OUT/'freeze.json') and record['model_sha256']==sha(dest)
        return
    pool,schema=CFG['model_pool_schema'][name]
    p=OUT/'rosters/training.npz'
    assert sha(p)==freeze['training']['sha256']
    keys=['TYPE','ls_id','identity','label_Mg','label_mu','snr_parallax','common_mag0','w1','wise_flux','wise_flux_ivar','wise_mw_transmission']
    t=read(p,keys)
    mask=t['w1'] if pool=='w10' else t['snr_parallax']>=(20 if pool=='g20' else 10)
    t=take(t,mask)
    assert (t['TYPE']==b'PSF').all() and np.isfinite(t['label_Mg']).all()
    mags=inputs(schema,t['common_mag0'],t); assert np.isfinite(mags).all()
    y=t['label_Mg']; start=time.monotonic()
    model=HistogramQRF(len(ADVISOR_FEATURES[schema]),feature_schema=schema,seed=20261127,max_features=1)
    model.forest.n_jobs=workers
    model.fit(mags,y,np.full(len(y),-1,'i1'))
    model.forest.n_jobs=1
    model.colour_tree=(model.nn,model.mean,model.scale,model.radius,model.lo,model.hi) if schema=='C' else colour_tree(mags)
    model.training_g_limits=np.quantile(mags[:,0],[0,.005,.995,1.])
    model.training_identity=t['identity']; model.training_LSID=t['ls_id']
    temporary=dest.with_suffix('.tmp');joblib.dump(model,temporary);temporary.replace(dest)
    pars=model.forest.get_params()
    assert type(pars['max_features']) is int and pars['max_features']==1
    recdata=dict(model=name,features=ADVISOR_FEATURES[schema],pool=pool,training_n=len(y),unit_weight=True,
           identity_sha256=digest(t['identity']),LSID_sha256=digest(t['ls_id']),target_sha256=digest(y),
           freeze=sha(OUT/'freeze.json'),config=sha(CONFIG),forest=pars,bin_width=model.bin_width,
           model_sha256=sha(dest),radius=model.radius,colour_radius=model.colour_tree[3],g_limits=model.training_g_limits,
           seconds=time.monotonic()-start,peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,job=os.environ['SLURM_JOB_ID'])
    save_json(rec,recdata);print(name,len(y),recdata['seconds'],flush=True)


def chunk(idx):
    model,p,transform=STATE
    q=take(p,idx);schema=model.feature_schema
    z=forecast(model,q['flux'],q['flux_ivar'],q['mw_transmission'],q['identity'],q['north'],*transform,
               draws=128,wise=ir_input(schema,q))
    optical=magnitudes(q['flux'].astype(float),q['mw_transmission'].astype(float))
    optical[q['north']]=to_common(optical[q['north']],transform[0])
    np.testing.assert_allclose(optical,q['common_mag0'],rtol=0,atol=1e-5)
    ir=ir_input(schema,q)
    raw=optical if ir is None else np.column_stack((optical,magnitudes(ir[0].astype(float),ir[2].astype(float))))
    x=model.feature_matrix(raw)
    normal=(x-model.mean)/model.scale
    d=model.nn.kneighbors(normal,n_neighbors=10)[0][:,-1]
    local=model.nn._tree.query_radius(normal,r=model.radius,count_only=True)
    tree,mean,scale,r,lo,hi=model.colour_tree
    c=-np.diff(optical,axis=1)
    cdist=tree.kneighbors((c-mean)/scale,n_neighbors=10)[0][:,-1]
    inside=(d<=model.radius)&((x>=model.lo)&(x<=model.hi)).all(1)
    return dict(idx=idx,row=idx[z['rows']],supported=z['supported'],input_supported=inside,
                numerical_failure=inside&~z['supported'],distance10=d,local_count=local,
                colour_supported=(cdist<=r)&((c>=lo)&(c<=hi)).all(1),
                g_boundary=(q['common_mag0'][:,0]<model.training_g_limits[1])|(q['common_mag0'][:,0]>model.training_g_limits[2]),
                **{k:z[k] for k in ('mu','mass','mu_edges','ambiguous','rejected')})


def apply(name,workers):
    global STATE
    require_compute()
    root=OUT/'models'; model=joblib.load(root/f'{name}.joblib',mmap_mode='r')
    rec=root/f'{name}.json'
    freeze=json.loads((OUT/'freeze.json').read_text());transform=model_inputs()[0]
    for role,binding in freeze['roles'].items():
        dest=OUT/'predictions'/role/f'{name}.npz'
        dest.parent.mkdir(parents=True,exist_ok=True);stamp=dest.with_suffix('.json')
        if stamp.exists():
            meta=json.loads(stamp.read_text())
            assert meta['model']==sha(rec) and meta['sha256']==sha(dest)
            continue
        path=OUT/'rosters'/f'{role}.npz'
        assert sha(path)==binding['sha256']
        p=read(path)
        assert (p['TYPE']==b'PSF').all() and not np.intersect1d(model.training_identity,p['identity']).size
        n=len(p['ls_id']);asked=p['w1'] if name in ('Gaia-Wopt10','Gaia-W1CM10') else np.ones(n,bool)
        idx=np.flatnonzero(asked);start=time.monotonic()
        STATE=model,p,transform
        with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as executor:
            parts=list(executor.map(chunk,[idx[i:i+768] for i in range(0,len(idx),768)]))
        z=dict(ls_id=p['ls_id'],TYPE=p['TYPE'],asked=asked)
        for k,dtype,fill in [('supported',bool,False),('input_supported',bool,False),('numerical_failure',bool,False),('colour_supported',bool,False),('g_boundary',bool,False),
                             ('local_count',int,-1),('distance10',float,np.nan)]:
            z[k]=np.full(n,fill,dtype)
            for part in parts:z[k][part['idx']]=part[k]
        for k,shape,dtype in [('row',(0,),int),('mu',(0,5),float),('mass',(0,len(model.centers)),'f4'),
                              ('mu_edges',(0,len(model.edges)),float),('ambiguous',(0,),bool),('rejected',(0,),'u2')]:
            z[k]=np.concatenate([b[k] for b in parts]) if parts else np.empty(shape,dtype)
        np.testing.assert_array_equal(z['row'],np.flatnonzero(z['supported']))
        np.testing.assert_allclose(z['mass'].sum(1,dtype=float),1,atol=1e-7)
        atomic_npz(dest,**z)
        save_json(stamp,dict(model=sha(rec),roster=binding['sha256'],sha256=sha(dest),n=n,asked=len(idx),
                             supported=len(z['row']),seconds=time.monotonic()-start,job=os.environ['SLURM_JOB_ID']))
        print(name,role,len(z['row']),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['fit','apply']);ap.add_argument('model',choices=CFG['model_pool_schema'])
    ap.add_argument('workers',type=int);args=ap.parse_args()
    (fit if args.stage=='fit' else apply)(args.model,args.workers)
