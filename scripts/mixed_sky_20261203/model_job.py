"""Train once per frozen roster and propagate paired joint photometric draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import os,time,resource
import joblib
import numpy as np
from scipy.spatial import cKDTree
from mixed_common import *
from sky_model import DirectionForest
from photdis.baseline_v0 import HistogramQRF
from photdis.unified_qrf import forecast
from unified_sample_model import model_inputs

def model_path(name):
    return (GAIA if name in ('Gaia-C10','Gaia-CM10') else ROOT)/'models'/f'{name}.joblib'

def fit(name,workers):
    require_compute()
    freeze=json.loads((ROOT/'freeze.json').read_text());path=model_path(name)
    path.parent.mkdir(exist_ok=True);rec=path.with_suffix('.json')
    if rec.exists():
        r=json.loads(rec.read_text());assert sha(path)==r['sha256'] and r['protocol']==sha(PROTOCOL) and r['freeze']==sha(ROOT/'freeze.json');return
    sky=name in SKY;gaia=name.startswith('Gaia-')
    pool=(GAIA if gaia else ROOT)/'rosters/training.npz'
    assert sha(pool)==(json.loads((GAIA/'freeze.json').read_text())['training']['sha256'] if gaia else freeze['training_sha'])
    p=read(pool,('TYPE','ls_id','identity','label_Mg','common_mag0','l','b'))
    assert (p['TYPE']==b'PSF').all()
    mags=p['common_mag0']; y=p['label_Mg'];schema='CM' if 'CM' in name else 'C'
    model=(DirectionForest if sky else HistogramQRF)(3 if schema=='CM' else 2,seed=20261127,feature_schema=schema,max_features=1)
    if sky:mags=np.column_stack((mags,omega(p['l'],p['b'])))
    model.forest.n_jobs=workers;t=time.monotonic()
    model.fit(mags,y,np.full(len(y),-1,'i1'),fit_support=not sky)
    model.forest.n_jobs=1
    tmp=path.with_suffix('.tmp');joblib.dump(model,tmp);tmp.replace(path)
    save_json(rec,dict(name=name,pool=sha(pool),n=len(y),target=digest(y),identity=digest(p['identity']),freeze=sha(ROOT/'freeze.json'),protocol=sha(PROTOCOL),sha256=sha(path),seconds=time.monotonic()-t,peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,job=os.environ['SLURM_JOB_ID']))

def chunk(idx):
    model,support,p,trans,sky=STATE
    q=take(p,idx)
    z=forecast(model,q['flux'],q['flux_ivar'],q['mw_transmission'],q['identity'],q['north'],*trans,draws=128,
               fixed_features=omega(q['l'],q['b']) if sky else None,support_model=support)
    return dict(row=idx[z['rows']],**{k:z[k] for k in ('supported','mu','mu_edges','mass','rejected')})

def apply(name,workers,roles):
    global STATE
    require_compute()
    path=model_path(name);rec=path.with_suffix('.json');model=joblib.load(path,mmap_mode='r')
    sky=name in SKY;support=model
    if sky:
        parent=joblib.load(model_path(name.removesuffix('-Omega')),mmap_mode='r')
        support=HistogramQRF(3,feature_schema='CM',max_features=1)
        for attr in ('nn','mean','scale','radius','lo','hi'):
            setattr(support,attr,getattr(parent,attr))
        del parent
    trans=model_inputs()[0]
    for role in roles:
        dest=ROOT/'predictions'/role/f'{name}.npz';dest.parent.mkdir(exist_ok=True,parents=True);stamp=dest.with_suffix('.json')
        p=roster(role);assert (p['TYPE']==b'PSF').all()
        if 'l' not in p:
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            pos=SkyCoord(p['RA']*u.deg,p['DEC']*u.deg).galactic;p.update(l=pos.l.deg,b=pos.b.deg)
        if stamp.exists():
            r=json.loads(stamp.read_text());assert sha(dest)==r['sha256'] and r['model']==sha(rec) and r['ids']==digest(p['ls_id']);continue
        STATE=model,support,p,trans,sky;n=len(p['ls_id'])
        with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as ex:
            parts=list(ex.map(chunk,[np.arange(i,min(i+384,n)) for i in range(0,n,384)]))
        out={k:np.concatenate([b[k] for b in parts]) for k in parts[0]}
        assert np.array_equal(np.flatnonzero(out['supported']),out['row'])
        np.testing.assert_allclose(out['mass'].sum(1,dtype=float),1,atol=1e-7)
        if sky:
            parent=name.removesuffix('-Omega');old=(GAIA if parent=='Gaia-CM10' and role!='GD-1' else ROOT)/'predictions'/role/f'{parent}.npz'
            np.testing.assert_array_equal(read(old,['supported'])['supported'],out['supported'])
        atomic_npz(dest,ls_id=p['ls_id'],TYPE=p['TYPE'],**out)
        save_json(stamp,dict(model=sha(rec),ids=digest(p['ls_id']),sha256=sha(dest),n=n,supported=len(out['row']),job=os.environ['SLURM_JOB_ID']))
        print(name,role,len(out['row']),flush=True)

if __name__=='__main__':
    import sys
    stage,name,w=sys.argv[1:4];workers=int(w)
    if stage=='fit':fit(name,workers)
    else:apply(name,workers,sys.argv[4:] or rolelist())
