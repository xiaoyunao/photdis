"""Recover the original four-cluster member list and fill only missing validation predictions."""
import sys,json
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import joblib
import numpy as np
import pandas as pd
import evaluation as ev
import model_job
import inference
from mixed_common import roster,read,sha,digest,atomic_npz,save_json,take,omega,require_compute
from paired_evaluation import AD,physical
from photdis_closeout_systems import CLUSTER_PREFIX,cluster_recovery,member_inputs,FROZEN
from photdis_advisor_models import receipt_read
from photdis.stage1 import galactic
from photdis_advisor_statistics import normal_log_score
from unified_sample_production import histogram_cdf
from unified_sample_model import model_inputs
from physics import NAMES as PHYSICAL_NAMES
from field_final import OUT,TAB,C,routed
ROLE='fixed_review_clusters'
EMP=['Mix-CM10','Gaia-CM10','Mix-CM10-Omega']
PHY=['G','H','K']
DIR=OUT/'cluster'
def ids_to(parent,ids):
    order=np.argsort(parent);x=order[np.searchsorted(parent[order],ids)]
    np.testing.assert_array_equal(parent[x],ids)
    return x
def store_arm(name,z):
    dest=DIR/(name+'.npz')
    atomic_npz(dest,**{k:z[k] for k in ['row','mass','mu_edges','mu','supported']})
    save_json(dest.with_suffix('.json'),dict(sha256=sha(dest),rows=len(z['row']),identity=digest(z['row'])))
def ready(name):
    dest=DIR/(name+'.npz')
    if not dest.with_suffix('.json').exists():return False
    assert sha(dest)==json.loads(dest.with_suffix('.json').read_text())['sha256']
    return True
def merge(full,parts):
    pieces=[(ind[z['row']],z) for ind,z in parts if len(z['row'])]
    ix=np.concatenate([i for i,z in pieces]);o=np.argsort(ix)
    assert len(np.unique(ix))==len(ix)
    out={k:np.concatenate([z[k] for _,z in pieces])[o] for k in ['mass','mu_edges','mu']}
    return dict(row=ix[o],supported=np.isin(np.arange(full),ix),**out)
def prepare():
    DIR.mkdir(parents=True,exist_ok=True);TAB.mkdir(exist_ok=True)
    originals=member_inputs()
    freeze=json.loads((FROZEN/'model/freeze.json').read_text())
    train=read(FROZEN/'training'/(freeze['selected']+'.npz'),['identity'])['identity']
    scales={s:tuple(np.median(originals[k][originals['system']==s]) for k in ['mu','scale_common_sigma']) for s in CLUSTER_PREFIX}
    p,_,_=cluster_recovery(originals,scales,train)
    keep=(p['system']!='M5')&~p['in_common_training']
    p=take(p,keep);p['identity']=p['source_id'];p['l'],p['b']=galactic(p['RA'],p['DEC'])
    assert (p['TYPE']==b'PSF').all() and len(np.unique(p['ls_id']))==len(p['ls_id'])
    full,_=receipt_read(AD,ROLE)
    ids=ids_to(p['ls_id'],full['ls_id'])
    np.testing.assert_array_equal(np.sort(ids),np.flatnonzero(p['common_observed_r']<21))
    for key in ['system','common_mag0','mu','phase','TYPE']:
        np.testing.assert_array_equal(p[key][ids],full[key])
    p['q12']=np.zeros(len(p['ls_id']),bool);p['q12'][ids]=full['q12']
    p['weight']=np.ones(len(p['ls_id']))
    p['old_review']=np.isin(p['ls_id'],roster(ROLE)['ls_id'])
    atomic_npz(DIR/'roster.npz',**p)
    if not ready(C):store_arm(C,ev.production(p))
    for name in ['CM','W-C1']:
        path=AD/'predictions'/ROLE/(name+'.npz')
        assert sha(path)==json.loads(path.with_suffix('.json').read_text())['sha256']
        z=read(path);np.testing.assert_array_equal(z['ls_id'],full['ls_id'])
        store_arm(name,merge(len(p['ls_id']),[(ids,z)]))
    z,sw=routed(p,read(DIR/(C+'.npz')),read(DIR/'W-C1.npz'));store_arm('R_prod',z)
    atomic_npz(DIR/'switch.npz',ls_id=p['ls_id'],switched=sw)
    print('original members',len(sw),'bright',len(ids),'routes',sw.sum(),flush=True)
def empirical(name,workers):
    if ready(name):return
    p=read(DIR/'roster.npz');q=roster(ROLE)
    old=ev.arms(ROLE,q,[name])[name];oldidx=ids_to(p['ls_id'],q['ls_id'])
    missing=np.flatnonzero((p['common_observed_r']<21)&~p['old_review'])
    model=joblib.load(model_job.model_path(name),mmap_mode='r')
    direction=name.endswith('Omega')
    parent=joblib.load(model_job.model_path('Mix-CM10'),mmap_mode='r') if direction else model
    model_job.STATE=model,parent,take(p,missing),model_inputs()[0],direction
    chunks=[np.arange(i,min(i+384,len(missing))) for i in range(0,len(missing),384)]
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:parts=list(pool.map(model_job.chunk,chunks))
    new={k:np.concatenate([z[k] for z in parts]) for k in parts[0]}
    result=merge(len(p['ls_id']),[(oldidx,old),(missing,new)])
    if direction:np.testing.assert_array_equal(result['row'],read(DIR/'Mix-CM10.npz',['row'])['row'])
    store_arm(name,result);print(name,'missing evaluated',len(missing),flush=True)
def phys(workers,first_chunk=0,last_chunk=None,assemble=True):
    if all(ready(name) for name in PHY):return
    p=read(DIR/'roster.npz');q,cached=physical(ROLE)
    proto=inference.doc(inference.OUT/'protocol.json');cal=proto['calibration'];state=inference.model_state(cal)
    missing=np.flatnonzero(~p['old_review']);old=ids_to(p['ls_id'],q['ls_id'])
    blocks=DIR/'physical_chunks';blocks.mkdir(exist_ok=True)
    def split(ix,z):
        return dict(indices=ix,edges=z['edges'],**{key:z[key][:,[PHYSICAL_NAMES.index(g) for g in PHY]] for key in ['mass','mu']})
    for j in range(384*first_chunk,min(len(missing),384*last_chunk) if last_chunk is not None else len(missing),384):
        x=missing[j:j+384];path=blocks/f'{j:06}.npz';m=path.with_suffix('.json')
        if m.exists() and json.loads(m.read_text())==dict(sha256=sha(path),ids=digest(p['ls_id'][x])):continue
        z=inference.run_rows(take(p,x),cal,state,proto['mu_step'],proto['mu_limits'],workers)
        np.testing.assert_array_equal(p['ls_id'][x],z['ls_id'])
        atomic_npz(path,**split(x,z));save_json(m,dict(sha256=sha(path),ids=digest(p['ls_id'][x])))
    if not assemble:return
    cached=split(old,cached);parts=[cached]+[read(f) for f in sorted(blocks.glob('*.npz'))]
    for j,name in enumerate(PHY):
        subsets=[]
        for z in parts:
            n=len(z['indices']);mass=z['mass'][:,j]
            subsets.append((z['indices'],dict(row=np.arange(n),mass=mass,mu=z['mu'][:,j],mu_edges=np.broadcast_to(z['edges'],(n,len(z['edges']))))))
        store_arm(name,merge(len(p['ls_id']),subsets))
def export(names=None):
    p=read(DIR/'roster.npz');n=len(p['ls_id'])
    cols={k:p[k] for k in ['ls_id','system','phase','mu','scale_common_sigma','common_observed_r','old_review','sky_block','q12']}
    cols.update(gr=p['common_mag0'][:,0]-p['common_mag0'][:,1],Mr=p['common_mag0'][:,1]-p['mu'],switched=read(DIR/'switch.npz')['switched'])
    pd.DataFrame(cols).to_csv(TAB/'cluster_roster.csv.gz',index=False)
    for name in (names or [C,'CM','R_prod',*EMP,*PHY]):
        assert ready(name);a=read(DIR/(name+'.npz'));i=a['row'];q=a['mu'];mu=p['mu'][i]
        assert (np.diff(q)>=0).all() and np.allclose(a['mass'].sum(1),1,atol=2e-6)
        e=a['mu_edges'];m=a['mass']
        out=dict(ls_id=p['ls_id'][i],mu50=q[:,2],mu16=q[:,1],mu84=q[:,3],mu025=q[:,0],mu975=q[:,4],
                 window=histogram_cdf(e,m,mu+.5)-histogram_cdf(e,m,mu-.5),near=histogram_cdf(e,m,10.),
                 score=normal_log_score(e,m,mu,p['scale_common_sigma'][i]))
        pd.DataFrame(out).to_csv(TAB/f'cluster_{name}_plot.csv.gz',index=False)
if __name__=='__main__':
    require_compute();stage=sys.argv[1]
    if stage=='prepare':prepare()
    elif stage=='physical':phys(int(sys.argv[2]))
    elif stage=='physical-range':phys(*map(int,sys.argv[2:5]),assemble=False)
    elif stage=='export':export(sys.argv[2:])
    else:
        for name in EMP:empirical(name,int(sys.argv[2]))
