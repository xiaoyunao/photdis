"""Apply the two frozen colour heads without optical fallback for W1-qualified rows."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
import time

import joblib
import numpy as np

from empirical import assemble
from inputs import enrich, w1_mask, match
from mixed_common import atomic_npz, digest, read, require_compute, save_json, sha, take
from photdis_advisor_models import ir_input
from photdis.unified_qrf import forecast
from prepare import DEC3, FROZEN, ROOT, checked, doc
from unified_sample_model import model_inputs
from unified_sample_production import DISTANCE_EDGES, layers

HEADS=('A_grz','A_grzW1')


def cpu_seconds():
    times=[resource.getrusage(k) for k in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    return sum(t.ru_utime+t.ru_stime for t in times)


def input_bytes():
    return int(next(line.split()[1] for line in Path('/proc/self/io').read_text().splitlines()
                    if line.startswith('read_bytes:')))


def model_binding():
    return {name:doc(DEC3/'models'/f'{name}.json')['model_sha256'] for name in HEADS}


def context():
    frozen=model_binding()
    paths=[DEC3/'models'/f'{name}.joblib' for name in HEADS]
    for path in paths:
        assert sha(path)==frozen[path.stem]
    return [joblib.load(path,mmap_mode='r') for path in paths],model_inputs()[0]


def chunk(idx):
    p, (models,transform) = STATE
    q=take(p,idx)
    arms=[]
    for branch,model in enumerate(models):
        rows=np.flatnonzero(q['use_w1']==bool(branch))
        if not len(rows):
            continue
        t=take(q,rows)
        z=forecast(model,t['flux'],t['flux_ivar'],t['mw_transmission'],t['identity'],t['north'],
                   *transform,draws=128,wise=ir_input(model.feature_schema,t))
        if len(z['rows']):
            arms.append((idx[rows[z['rows']]],z))
    return arms


def predict(p,models,workers,cache=None):
    global STATE
    assert (p['TYPE']==b'PSF').all() and len(np.unique(p['ls_id']))==len(p['ls_id'])
    keys=('ls_id','identity','north','flux','flux_ivar','mw_transmission','use_w1','wise_flux','wise_flux_ivar','wise_mw_transmission')
    STATE={k:p[k] for k in keys},models
    reuse=[]
    missing=np.ones(len(p['ls_id']),bool)
    if cache is not None:
        pos=match(p['ls_id'],cache['ls_id'])
        valid=pos>=0
        missing[pos[valid]]=False
        np.testing.assert_array_equal(p['use_w1'][pos[valid]],cache['use_w1'][valid])
        keep=valid[cache['row']]
        reuse=[(pos[cache['row'][keep]],{k:cache[k][keep] for k in ('mu','mass','mu_edges')})]
    idx=np.flatnonzero(missing)
    batches=[idx[j:j+768] for j in range(0,len(idx),768)]
    if batches:
        with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
            for output in pool.map(chunk,batches):
                reuse.extend(output)
    z=assemble(p,reuse) if any(len(i) for i,_ in reuse) else dict(
        row=np.empty(0,int),supported=np.zeros(len(missing),bool),mass=np.empty((0,0)),
        mu_edges=np.empty((0,1)),mu=np.empty((0,5)))
    np.testing.assert_allclose(z['mass'].sum(1,dtype=float),1,atol=2e-7)
    assert (np.diff(z['mu_edges'],axis=1)>0).all()
    assert np.isfinite(z['mu']).all()
    z['ls_id']=p['ls_id']
    z['use_w1']=p['use_w1']
    return z


def frozen_cache():
    path=DEC3/'predictions/fixed_review_fields_A.npz'
    return checked(path,doc(path.with_suffix('.json'))['sha256'])


def rosters(role,workers,models):
    roster=ROOT/f'{role}.npz'
    p=checked(roster,doc(ROOT/'inputs.json')[role]['sha256'])
    cache=frozen_cache()
    saved=checked(DEC3/'inputs/fixed_review_fields.npz',doc(DEC3/'inputs/receipt.json')['fixed_review_fields']['sha256'])
    j=match(p['ls_id'],saved['ls_id'])
    keep=j>=0
    for k in ('identity','flux','flux_ivar','mw_transmission','north'):
        np.testing.assert_array_equal(p[k][j[keep]],saved[k][keep])
    ir=keep&saved['use_w1']
    for k in ('wise_flux','wise_flux_ivar','wise_mw_transmission'):
        np.testing.assert_array_equal(p[k][j[ir],0],saved[k][ir,0])
    dest=ROOT/'A'/role
    dest.mkdir(parents=True,exist_ok=True)
    receipt=[]
    for first in range(0,len(p['ls_id']),12288):
        stop=min(first+12288,len(p['ls_id']))
        path=dest/f'{first:06}.npz'
        reference=path.with_suffix('.json')
        q=take(p,slice(first,stop))
        if reference.exists():
            info=doc(reference)
            assert info['sha256']==sha(path) and info['ids']==digest(q['ls_id'])
        else:
            z=predict(q,models,workers,cache)
            cache_union=np.isin(q['ls_id'],cache['ls_id'])
            atomic_npz(path,**z)
            info=dict(n=len(q['ls_id']),supported=len(z['row']),reused=int(cache_union.sum()),
                      sha256=sha(path),ids=digest(q['ls_id']))
            save_json(reference,info)
        receipt.append(info)
        print(role,stop,'/',len(p['ls_id']),info,flush=True)
    save_json(dest/'complete.json',receipt)


def sample_index():
    path=FROZEN/'sample/partitions.json'
    assert sha(path)==doc(path.with_name('complete.json'))['partitions_sha256']
    return [x for x in doc(path) if x['counts']['sample']]


def pack(p,models,workers,scratch,batch_rows):
    n=len(p['ls_id'])
    step=float(models[0][0].bin_width)
    width=max(len(m.centers) for m in models[0])
    n_batch=min(n,batch_rows)
    mass=(np.lib.format.open_memmap(scratch/'mass.npy',mode='w+',dtype='f4',shape=(n,width))
          if n>n_batch else np.empty((n,width),'f4'))
    route=np.empty(n,'u1')
    values=np.empty((n,5),float)
    left=np.empty(n)
    row=np.empty(n,int)
    layer_total=np.zeros(len(DISTANCE_EDGES)-1)
    stop=0
    for first in range(0,n,n_batch):
        section=slice(first,first+n_batch)
        z=predict(take(p,section),models,workers)
        count=len(z['row'])
        origin=z['mu_edges'][:,0]
        c=z['mass'].shape[1]
        np.testing.assert_allclose(z['mu_edges'],origin[:,None]+step*np.arange(c+1),atol=1e-11)
        layer_total+=layers(z['mu_edges'],z['mass']).sum(0,dtype=float)
        route[section]=2*z['use_w1'].astype('u1')+z['supported'].astype('u1')
        end=stop+count
        row[stop:end]=first+z['row']
        values[stop:end]=z['mu']
        left[stop:end]=origin
        mass[stop:end,:c]=z['mass']
        mass[stop:end,c:]=0.
        stop=end
    np.testing.assert_allclose(layer_total.sum(),stop,atol=.05,rtol=0)
    return dict(ls_id=p['ls_id'],TYPE=p['TYPE'],route=route,row=row[:stop],mu=values[:stop],
                mu_left=left[:stop],mu_step=step,mass=mass[:stop]),layer_total


def production_part(entry,models,workers,dest,batch_rows=122880,on_ready=None):
    started=time.monotonic()
    cpu=cpu_seconds()
    reads=input_bytes()
    p=checked(Path(entry['path']),entry['sha256'])
    key=Path(entry['path']).parent.name
    n=len(p['ls_id'])
    assert n==entry['counts']['sample']
    p['partition']=np.full(n,key)
    p['identity']=np.where(p['source_id']>0,p['source_id'],-p['ls_id'])
    enrich(p)
    p['use_w1']=w1_mask(p)
    loaded=time.monotonic()
    path=dest/f'{key}.npz'
    with TemporaryDirectory(dir=dest,prefix=f'.{key}-') as tmp:
        z,layer_total=pack(p,models,workers,Path(tmp),batch_rows)
        computed=time.monotonic()
        atomic_npz(path,**z)
        saved=read(path)
        np.testing.assert_array_equal(saved['ls_id'],p['ls_id'])
        np.testing.assert_array_equal(saved['row'],np.flatnonzero(saved['route']%2))
        np.testing.assert_array_equal(saved['mu'],z['mu'])
        # Check round-trip serialization in row blocks to bound comparison buffers.
        for first in range(0,len(z['row']),batch_rows):
            section=slice(first,first+batch_rows)
            np.testing.assert_array_equal(saved['mass'][section],z['mass'][section])
        record=dict(partition=key,n=n,states=np.bincount(z['route'],minlength=4),input_bytes=Path(entry['path']).stat().st_size,
                    file_read_bytes=input_bytes()-reads,output_bytes=path.stat().st_size,cpu=cpu_seconds()-cpu,
                    wall=time.monotonic()-started,max_rss_kib=max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                                resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),load_time=loaded-started,forecast_time=computed-loaded,
                    sha256=sha(path),ids=digest(p['ls_id']),sample_sha=entry['sha256'],model=model_binding(),layer_total=layer_total)
        save_json(path.with_suffix('.json'),record)
        del saved
        if on_ready is not None:
            on_ready(p,z,key,record)
    print(record,flush=True)
    return record


def streaming_replay(models,workers):
    saved=ROOT/'production_replay'
    record=doc(saved/'benchmark.json')['partitions'][0]
    old=checked(saved/f"{record['partition']}.npz",record['sha256'])
    entry=next(x for x in sample_index() if Path(x['path']).parent.name==record['partition'])
    # Force staging to disk on one scanned sweep while using the same row limits.
    with TemporaryDirectory(dir=saved,prefix='.pack-validation-') as tmp:
        recent=production_part(entry,models,workers,Path(tmp),4096)
        result=checked(Path(tmp)/f"{record['partition']}.npz",recent['sha256'])
        for k in old:
            current=result[k]
            if k=='mass':
                assert (current[:,old[k].shape[1]:]==0).all()
                current=current[:,:old[k].shape[1]]
            np.testing.assert_array_equal(current,old[k])
        np.testing.assert_allclose(recent['layer_total'],record['layer_total'],atol=1e-8)
    save_json(saved/'streaming_check.json',dict(n=record['n'],batch_rows=4096,keys=list(old),
              original=record['sha256'],replay=recent['sha256']))

def replay(models,workers):
    dest=ROOT/'production_replay'
    dest.mkdir(exist_ok=True)
    p=read(DEC3/'inputs/fixed_review_fields.npz')
    idx=np.r_[np.flatnonzero(~p['use_w1'])[:128],np.flatnonzero(p['use_w1'])[:128]]
    q=take(p,idx)
    z=predict(q,models,workers)
    c=frozen_cache()
    np.testing.assert_array_equal(z['supported'],c['supported'][idx])
    j=np.searchsorted(c['row'],idx[z['row']])
    np.testing.assert_array_equal(c['row'][j],idx[z['row']])
    np.testing.assert_allclose(z['mu'],c['mu'][j],atol=1e-10)
    np.testing.assert_allclose(z['mass'],c['mass'][j],atol=1e-9)
    np.testing.assert_allclose(z['mu_edges'],c['mu_edges'][j],atol=1e-10)
    entries=sample_index()
    part=[]
    for region in ('north','south','south'):
        target=24000 if len(part)==2 else 12000
        selected=min((x for x in entries if Path(x['path']).parent.name.startswith(region) and x not in part),
                     key=lambda x:abs(x['counts']['sample']-target))
        part.append(selected)
    results=[production_part(e,models,workers,dest) for e in part]
    save_json(dest/'benchmark.json',dict(validation_rows=len(idx),workers=workers,partitions=results))


def finalize(dest):
    entries=sample_index()
    # Retain the freeze order for reproducible aggregation and join ownership.
    records=[]
    expect=set()
    frozen=model_binding()
    for entry in entries:
        key=Path(entry['path']).parent.name
        path=dest/f'{key}.npz'
        record=doc(path.with_suffix('.json'))
        assert key not in expect and record['partition']==key
        assert record['model']==frozen and record['sample_sha']==entry['sha256'] and record['sha256']==sha(path)
        assert sum(record['states'])==record['n']==entry['counts']['sample']
        expect.add(key)
        records.append(record)
    assert len(records)==1730
    assert {p.stem for p in dest.glob('*.npz')}==expect
    state=np.sum([r['states'] for r in records],axis=0)
    assert state.sum()==293399980
    layer=np.sum([r['layer_total'] for r in records],axis=0)
    np.testing.assert_allclose(layer.sum(),state[1]+state[3],atol=2,rtol=0)
    save_json(dest/'partitions.json',records)
    save_json(dest/'complete.json',dict(n=int(state.sum()),state=state,pdfs=int(state[1]+state[3]),
        partitions=len(records),partitions_sha=sha(dest/'partitions.json'),layer_total=layer,
        model=frozen,edges_kpc=DISTANCE_EDGES[:-1],last_edge='infinity'))


def cli():
    require_compute()
    mode=sys.argv[1]
    if mode=='finalize':
        finalize(Path(sys.argv[2]))
        return
    workers=int(sys.argv[2])
    models=context()
    if mode=='replay':
        replay(models,workers)
    elif mode=='streaming_replay':
        streaming_replay(models,workers)
    elif mode in ('reference','coverage'):
        rosters(mode,workers,models)
    elif mode=='partition':
        # A distinct destination is required for a future full production run.
        dest=Path(sys.argv[3])
        dest.mkdir(exist_ok=True,parents=True)
        entries=sample_index()
        frozen=model_binding()
        for entry in entries[int(sys.argv[4])::int(sys.argv[5])]:
            key=Path(entry['path']).parent.name
            rec=dest/f'{key}.json'
            if rec.exists():
                old=doc(rec)
                assert old['sample_sha']==entry['sha256'] and old['model']==frozen
                assert old['sha256']==sha(rec.with_suffix('.npz'))
            else:
                production_part(entry,models,workers,dest)
    else:
        raise ValueError(mode)


if __name__=='__main__':
    cli()
