"""Write and aggregate final-A flat sweep FITS, keeping the posterior NPZ linkage."""
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import partial
import os
import shutil
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import time

import fitsio
import healpy as hp
import numpy as np

from export_unified_distance_fits import CORE, BANDS
from final_a import context, model_binding, production_part, sample_index
from inputs import WISE, enrich, w1_mask
from mixed_common import atomic_npz, require_compute, save_json, sha
from photdis.baseline_v0 import summaries
from prepare import FROZEN, ROOT, GR_EDGES, R_EDGES, checked, doc
from unified_sample_catalogue import R_CELLS
from unified_sample_delivery import NSIDE
from unified_sample_production import DISTANCE_EDGES, MU_CUTS, layers

NPIX=hp.nside2npix(NSIDE)
NR=len(R_EDGES)-1
NGR=len(GR_EDGES)-1
NL=len(DISTANCE_EDGES)-1
ROUTES=('optical_unsupported','optical_pdf','w1_unsupported','w1_pdf')
QUANTILES=('025','16','50','84','975')
PLOT_R=np.linspace(13,23,51)
PLOT_GR=np.linspace(-.5,2.75,66)
PLOT_ABS=np.linspace(-7,19,79)
W1_FIELDS=tuple((x.replace('wise_','').upper()+'_W1',x,
                 'i4' if x.endswith(('nobs','wisemask')) else 'f4',
                 {'wise_flux':'nanomaggy','wise_flux_ivar':'nanomaggy**-2'}.get(x,'')) for x in WISE)
COLS=tuple((v[0],v[2],v[3]) for v in CORE)+tuple(
    (f'{name}_{band}',kind,unit) for name,_,kind,unit in BANDS for band in 'GRZ')+tuple(
    (v[0],v[2],v[3]) for v in W1_FIELDS)+(
    ('NORTH','?', ''),('ROUTE','u1',''),('HAS_PDF','?',''),('W1_ELIGIBLE','?',''),('W1_USED','?',''),
    ('MULTIMODAL','?',''),('PDF_ROW','i8',''),('HARD_LAYER','i2',''))+tuple(
    ('MU_P'+x,'f8','mag') for x in QUANTILES)+tuple(('DIST_P'+x+'_KPC','f8','kpc') for x in QUANTILES)+(
    ('DIST_KPC','f8','kpc'),('DIST_ERR_KPC','f8','kpc'),('DIST_ERR_LO_KPC','f8','kpc'),('DIST_ERR_HI_KPC','f8','kpc'),
    ('LAYER_PROB','f8',(NL,),''),)
DTYPE=np.dtype([c[:-1] for c in COLS])
UNITS=[c[-1] for c in COLS]
DESCRIPTIONS={
    'NORTH':'Northern photometric system',
    'ROUTE':'0 optical unsupported, 1 optical PDF, 2 W1 unsupported, 3 W1 PDF',
    'HAS_PDF':'True when a posterior exists',
    'W1_ELIGIBLE':'Passes the frozen native W1 quality and S/N rules',
    'W1_USED':'A supported posterior includes the z-W1 colour',
    'MULTIMODAL':'At least two modes in the archived Photdis criterion; false when HAS_PDF is false',
    'PDF_ROW':'Zero-based row in NPZ mass, mu and mu_left; -1 if unavailable',
    'HARD_LAYER':'Zero-based shell of median distance, -1 if unavailable',
    'DIST_KPC':'Median distance (alias of DIST_P50_KPC)',
    'DIST_ERR_KPC':'Half of the central 68% distance interval width',
    'DIST_ERR_LO_KPC':'d50 minus d16',
    'DIST_ERR_HI_KPC':'d84 minus d50',
    'LAYER_PROB':'Eight posterior masses in the declared shell order',
}


def field_dictionary():
    cols=[]
    for c in COLS:
        name=c[0]
        desc=DESCRIPTIONS.get(name)
        if name.startswith('MU_P'):
            desc='Distance-modulus percentile '+name[4:].replace('025','2.5').replace('975','97.5')
        elif name.startswith('DIST_P'):
            desc='Distance percentile '+name[6:-4].replace('025','2.5').replace('975','97.5')
        cols.append(dict(name=name,dtype=c[1],unit=c[-1],description=desc or 'Frozen Legacy DR11 photometry, identity or quality',
                         **({'shape':c[2]} if len(c)==4 else {})))
    return dict(columns=cols, npz=dict(ls_id='full sweep LS_ID', TYPE='full sweep PSF type',
        route='full sweep ROUTE',row='zero-based FITS-row for each posterior',mu='five distance modulus quantiles',
        mu_left='first distance-modulus bin edge in each posterior',mu_step='common bin width in mag',
        mass='probability mass per bin, with zero padding on the right'),
        layers_kpc=[*DISTANCE_EDGES[:-1].tolist(),'infinity'], route=dict(enumerate(ROUTES)),
        missing='NaN for all numeric posterior fields, -1 for PDF_ROW and HARD_LAYER; consult HAS_PDF for MULTIMODAL',
        removed=['REJECTED_FLUX_DRAWS (the final forecast archive does not retain this diagnostic)'],
        r_bins_mag=['-infinity',*R_EDGES[1:]], gr_bins_mag=['-infinity',*GR_EDGES[1:-1],'infinity'])


def distance_fields(out,z,centers):
    route=z['route']
    if route.shape!=(len(out),) or np.any(route>3):
        raise ValueError('Invalid final-A model route')
    good=(route&1)==1
    rows=z['row']
    np.testing.assert_array_equal(rows,np.flatnonzero(good))
    out['ROUTE']=route
    out['HAS_PDF']=good
    out['W1_ELIGIBLE']=route>=2
    out['W1_USED']=route==3
    out['MULTIMODAL']=False
    out['PDF_ROW']=-1
    out['PDF_ROW'][rows]=np.arange(len(rows))
    out['HARD_LAYER']=-1
    for name in DTYPE.names:
        if name.startswith(('MU_P','DIST_','LAYER_PROB')):
            out[name].fill(np.nan)
    mu=z['mu']
    m=z['mass']
    origin=z['mu_left']
    step=float(z['mu_step'])
    assert mu.shape==(len(rows),5) and origin.shape==(len(rows),) and m.shape[0]==len(rows)
    assert np.isfinite(mu).all() and (np.diff(mu,axis=1)>=0).all() and np.isfinite(origin).all() and step>0
    for j in range(0,len(rows),8192):
        part=slice(j,j+8192)
        mass=m[part]
        ij=rows[part]
        assert np.isfinite(mass).all() and (mass>=0).all()
        np.testing.assert_allclose(mass.sum(axis=1,dtype=float),1,atol=2e-7,rtol=0)
        edges=origin[part,None]+step*np.arange(mass.shape[1]+1)
        q=mu[part]
        d=10**((q-10)/5)
        for k,pct in enumerate(QUANTILES):
            out['MU_P'+pct][ij]=q[:,k]
            out['DIST_P'+pct+'_KPC'][ij]=d[:,k]
        out['DIST_KPC'][ij]=d[:,2]
        out['DIST_ERR_KPC'][ij]=(d[:,3]-d[:,1])/2
        out['DIST_ERR_LO_KPC'][ij]=d[:,2]-d[:,1]
        out['DIST_ERR_HI_KPC'][ij]=d[:,3]-d[:,2]
        out['HARD_LAYER'][ij]=np.searchsorted(MU_CUTS,q[:,2],side='right')-1
        out['LAYER_PROB'][ij]=layers(edges,mass)
        # Restore each head's exact magnitude grid shape and orientation.
        for arm,center in enumerate(centers):
            chosen=(route[ij]>=2)==bool(arm)
            if chosen.any():
                _,_,out['MULTIMODAL'][ij[chosen]]=summaries(mass[chosen,:len(center)][:,::-1],center)
    assert np.all(out['HARD_LAYER'][rows]>=0) and np.all(out['HARD_LAYER'][rows]<NL)
    np.testing.assert_allclose(out['LAYER_PROB'][rows].sum(axis=1),1,atol=3e-7,rtol=0)
    return rows


def make_aggregates(out,rows):
    north=int(out['NORTH'][0])
    assert (out['NORTH']==north).all()
    route=out['ROUTE']
    r=out['R_COMMON']
    gr=out['MAG0_G']-out['MAG0_R']
    assert np.isfinite(r).all() and np.isfinite(gr).all() and (r<23).all()
    rb=np.searchsorted(R_EDGES[1:-1],r,side='right')
    gb=np.searchsorted(GR_EDGES[1:-1],gr,side='right')
    support_grid=np.bincount((rb*NGR+gb)*4+route,minlength=NR*NGR*4).reshape(NR,NGR,4)
    fine=np.stack([np.histogram2d(r[route==i],gr[route==i],bins=(PLOT_R,PLOT_GR))[0]
                   for i in range(4)],axis=-1).astype('i8')
    pixel=hp.ang2pix(NSIDE,out['RA'],out['DEC'],nest=True,lonlat=True)
    used,ix=np.unique(pixel,return_inverse=True)
    size=len(used)
    states=np.bincount(ix*4+route,minlength=4*size).reshape(size,4).T
    old_bins=np.searchsorted(R_CELLS[1:-1],r,side='right')
    r_sky=np.bincount(ix*(len(R_CELLS)-1)+old_bins,minlength=size*(len(R_CELLS)-1)).reshape(size,-1).T
    probabilities=out['LAYER_PROB'][rows]
    sky=np.array([np.bincount(ix[rows],w,minlength=size) for w in probabilities.T])
    hard=np.bincount(out['HARD_LAYER'][rows],minlength=NL)
    return dict(north=np.array(north),pixels=used,states=states,r_sky=r_sky,sky=sky,
                support_grid=support_grid,plot_grid=fine,hard=hard,multimodal=np.array(out['MULTIMODAL'].sum()))


def pdf_location(root,name):
    return root/'pdf'/f'{name}.npz'


def write_fits(p,z,key,record,root,centers):
    started=time.monotonic()
    source=pdf_location(root,key)
    dest=root/'fits'/f'{key}.fits'
    summary=root/'stats'/f'{key}.npz'
    manifest=root/'stats'/f'{key}.json'
    np.testing.assert_array_equal(p['ls_id'],z['ls_id'])
    np.testing.assert_array_equal(p['TYPE'],z['TYPE'])
    assert (p['TYPE']==b'PSF').all()
    out=np.empty(len(p['ls_id']),DTYPE)
    for name,k,_,_ in CORE:
        out[name]=p[k]
    for name,k,_,_ in BANDS:
        for i,band in enumerate('GRZ'):
            out[f'{name}_{band}']=p[k][:,i]
    for name,k,_,_ in W1_FIELDS:
        out[name]=p[k][:,0]
    out['NORTH']=p['north']
    rows=distance_fields(out,z,centers)
    np.testing.assert_array_equal(out['W1_ELIGIBLE'],w1_mask(p))
    counts=np.bincount(out['ROUTE'],minlength=4)
    np.testing.assert_array_equal(counts,record['states'])
    stats=make_aggregates(out,rows)
    np.testing.assert_allclose(stats['sky'].sum(axis=1),record['layer_total'],atol=.05,rtol=0)
    hdr={'SWEEP':key,'PDFSHA':record['sha256'],'SAMPLESHA':record['sample_sha'],'GRZSHA':record['model']['A_grz'],
         'W1SHA':record['model']['A_grzW1'],'PDFREL':f'../pdf/{source.name}','HASPDF':'(ROUTE & 1) == 1',
         'ERRDEF':'(d84-d16)/2','ERRLO':'d50-d16','ERRHI':'d84-d50',
         **{f'ROUTE{i}':int(n) for i,n in enumerate(counts)}}
    with TemporaryDirectory(dir=dest.parent,prefix=f'.{key}-') as tmp:
        stage=Path(tmp)/dest.name
        with fitsio.FITS(str(stage),'rw') as f:
            f.write(out,extname='PHOTDIS',header=hdr,units=UNITS)
            f[1].write_checksum()
        probes=np.unique(np.r_[np.linspace(0,len(out)-1,min(len(out),32),dtype=int),
                             [np.argmax(out['ROUTE']==i) for i,n in enumerate(counts) if n]])
        with fitsio.FITS(str(stage)) as f:
            h=f[1]
            h.verify_checksum()
            assert h.get_nrows()==len(out) and h.get_colnames()==list(DTYPE.names)
            assert h.read_header()['PDFSHA']==record['sha256']
            for k in DTYPE.names:
                value=h.read(rows=probes,columns=[k])[k]
                np.testing.assert_array_equal(value.astype(out[k].dtype),out[k][probes],err_msg=k)
        stage.replace(dest)
    atomic_npz(summary,**stats)
    save_json(manifest,dict(fits_sha=sha(dest),stats_sha=sha(summary),pdf_sha=record['sha256'],
                  n=len(out),states=counts,multimodal=int(stats['multimodal']),fits_bytes=dest.stat().st_size,
                  wall=time.monotonic()-started,job=os.environ.get('SLURM_JOB_ID')))


def directories(root):
    for dir_name in ('pdf','fits','stats','reports','logs'):
        (root/dir_name).mkdir(exist_ok=True,parents=True)


def verify_records(root,entry,audit_bytes=False):
    name=Path(entry['path']).parent.name
    pdf=pdf_location(root,name)
    p=doc(pdf.with_suffix('.json'))
    s=doc(root/'stats'/f'{name}.json')
    assert p['sample_sha']==entry['sha256'] and p['model']==model_binding()
    assert s['pdf_sha']==p['sha256'] and p['n']==s['n']==entry['counts']['sample']
    np.testing.assert_array_equal(s['states'],p['states'])
    if audit_bytes:
        assert sha(pdf)==p['sha256'] and sha(root/'fits'/f'{name}.fits')==s['fits_sha']
    return name,p,s


def apply_one(entry,root,models,workers):
    name=Path(entry['path']).parent.name
    stage=pdf_location(root,name)
    centers=[head.centers for head in models[0]]
    export=partial(write_fits,root=root,centers=centers)
    if not stage.with_suffix('.json').exists():
        production_part(entry,models,workers,stage.parent,on_ready=export)
        return
    record=doc(stage.with_suffix('.json'))
    assert record['model']==model_binding() and record['sample_sha']==entry['sha256']
    if (root/'stats'/f'{name}.json').exists():
        verify_records(root,entry,audit_bytes=True)
        return
    saved=checked(stage,record['sha256'])
    source=checked(Path(entry['path']),entry['sha256'])
    source['partition']=np.full(len(source['ls_id']),name)
    enrich(source)
    export(source,saved,name,record)
    print('FITS and PDF verified:',name,flush=True)


def allocation(entries,groups=64):
    size=np.zeros(groups,dtype='i8')
    result=[[] for _ in range(groups)]
    for e in sorted(entries,key=lambda x:(-x['counts']['sample'],x['path'])):
        j=np.argmin(size)
        result[j].append(e)
        size[j]+=e['counts']['sample']
    return result


def audit(root,records,n_expected,workers):
    maps=dict(states=np.zeros((2,4,NPIX),'i8'),r_counts=np.zeros((2,len(R_CELLS)-1,NPIX),'i8'),
              layer_pdf_mass=np.zeros((2,NL,NPIX)),support_grid=np.zeros((2,NR,NGR,4),'i8'),
              plot_grid=np.zeros((2,len(PLOT_R)-1,len(PLOT_GR)-1,4),'i8'),hard=np.zeros((2,NL),'i8'),multimodal=np.zeros(2,'i8'))
    index=[]
    with ThreadPoolExecutor(workers) as pool:
        for name,p,s in pool.map(partial(verify_records,root,audit_bytes=True),records):
            t=checked(root/'stats'/f'{name}.npz',s['stats_sha'])
            side,px=int(t['north']),t['pixels']
            maps['states'][side][:,px]+=t['states']
            maps['r_counts'][side][:,px]+=t['r_sky']
            maps['layer_pdf_mass'][side][:,px]+=t['sky']
            maps['support_grid'][side]+=t['support_grid']
            maps['plot_grid'][side]+=t['plot_grid']
            maps['hard'][side]+=t['hard']
            maps['multimodal'][side]+=t['multimodal']
            index.append(dict(partition=name,north=bool(side),rows=p['n'],supported=p['states'][1]+p['states'][3],
                 **dict(zip(ROUTES,p['states'])),pdf=f'pdf/{name}.npz',fits=f'fits/{name}.fits',
                 pdf_sha256=p['sha256'],fits_sha256=s['fits_sha'],sample_sha256=p['sample_sha'],
                 identity_sha256=p['ids'],pdf_bytes=p['output_bytes'],fits_bytes=s['fits_bytes'],
                 predict_wall_s=p['wall'],predict_cpu_s=p['cpu'],predict_read_bytes=p['file_read_bytes'],
                 predict_max_rss_kib=p.get('max_rss_kib'),reused_pilot=p.get('reused_pilot',False),
                 export_wall_s=s['wall']))
    totals=maps['states'].sum((0,2))
    pdf=int(totals[1]+totals[3])
    assert totals.sum()==n_expected and maps['hard'].sum()==pdf and maps['r_counts'].sum()==n_expected
    assert maps['support_grid'].sum()==n_expected
    np.testing.assert_array_equal(totals,maps['support_grid'].sum((0,1,2)))
    np.testing.assert_allclose(maps['layer_pdf_mass'].sum(),pdf,atol=2,rtol=0)
    if n_expected==293399980:
        assert len(records)==1730
        for family,ext in [('pdf','npz'),('fits','fits')]:
            assert {x.stem for x in (root/family).glob('*.'+ext)}=={row['partition'] for row in index}
        parent=doc(FROZEN/'sample/complete.json')
        np.testing.assert_array_equal(maps['r_counts'].sum((0,2)),parent['r_bin_counts'])
    report=root/'reports'
    with (report/'partition_index.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(index[0]))
        w.writeheader()
        w.writerows(index)
    atomic_npz(report/'catalogue_sky.npz',**maps,nside=np.array(NSIDE), observed_r_edges=np.asarray(R_CELLS),
               shell_distance_kpc=DISTANCE_EDGES, plot_r=PLOT_R, plot_gr=PLOT_GR, sky_order=np.array('NESTED'),sky_frame=np.array('ICRS'))
    save_json(report/'field_dictionary.json',field_dictionary())
    with (report/'magnitude_counts.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['hemisphere','r_low','r_high','objects','with_pdf','pdf_fraction',*ROUTES])
        for side,region in enumerate(('south','north')):
            for lo,hi,line in zip(R_EDGES[:-1],R_EDGES[1:],maps['support_grid'][side].sum(1)):
                supported=line[1]+line[3]
                w.writerow([region,lo,hi,line.sum(),supported,supported/line.sum() if line.sum() else '',*line])
    with (report/'distance_layers.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['distance_lo_kpc','distance_hi_kpc','integrated_pdf_mass','median_distance_count'])
        w.writerows(zip(DISTANCE_EDGES[:-1],DISTANCE_EDGES[1:],maps['layer_pdf_mass'].sum((0,2)),maps['hard'].sum(0)))
    save_json(report/'complete.json',dict(sources=int(n_expected),pdfs=pdf,without_pdf=int(n_expected-pdf),
        routes=dict(zip(ROUTES,totals)),w1_eligible=int(sum(totals[2:])),w1_used=int(totals[3]),
        n_partitions=len(index),multimodal=maps['multimodal'].sum(),model=model_binding(),
        freeze_sha=sha(FROZEN/'sample/complete.json'),partition_index_sha256=sha(report/'partition_index.csv'),
        sky_sha256=sha(report/'catalogue_sky.npz'),layer_pdf_mass=maps['layer_pdf_mass'].sum((0,2)),
        hard=maps['hard'].sum(0),pdf_bytes=sum(row['pdf_bytes'] for row in index),
        fits_bytes=sum(row['fits_bytes'] for row in index),matches_frozen_identity=True))
    print('Catalogue closure:',n_expected,pdf,'from',len(index),'verified sweep pairs',flush=True)


def pilot(root):
    baseline=ROOT/'production_replay'
    centers=[head.centers for head in context()[0]]
    for legacy in doc(baseline/'benchmark.json')['partitions']:
        name=legacy['partition']
        entry=next(e for e in sample_index() if Path(e['path']).parent.name==name)
        path=baseline/f'{name}.npz'
        source=checked(Path(entry['path']),entry['sha256'])
        source['partition']=np.full(len(source['ls_id']),name)
        enrich(source)
        z=checked(path,legacy['sha256'])
        record=dict(legacy,sample_sha=entry['sha256'],model=model_binding())
        # The test consumes old predictions and bytes, independently of the full run.
        if not pdf_location(root,name).exists():
            pdf_location(root,name).symlink_to(path)
        save_json(pdf_location(root,name).with_suffix('.json'),record)
        write_fits(source,z,name,record,root,centers)
    used=[e for e in sample_index() if pdf_location(root,Path(e['path']).parent.name).exists()]
    audit(root,used,sum(x['counts']['sample'] for x in used),2)


def adopt_pilot(root):
    pilot_root=root.with_name(root.name+'_pilot')
    expected=doc(pilot_root/'reports/complete.json')
    entries={Path(e['path']).parent.name:e for e in sample_index()}
    names=[x.stem for x in (pilot_root/'pdf').glob('*.json')]
    assert len(names)==expected['n_partitions']==3
    for name in sorted(names):
        _,p,s=verify_records(pilot_root,entries[name],audit_bytes=True)
        if pdf_location(root,name).with_suffix('.json').exists():
            verify_records(root,entries[name],audit_bytes=True)
            continue
        with TemporaryDirectory(dir=root,prefix=f'.adopt-{name}-') as tmp:
            temp=Path(tmp)
            for family,ext,expected_sha in (
                    ('pdf','npz',p['sha256']),('fits','fits',s['fits_sha']),('stats','npz',s['stats_sha'])):
                tag=name+'.'+ext
                shutil.copyfile(pilot_root/family/tag,temp/tag)
                assert sha(temp/tag)==expected_sha
                (temp/tag).replace(root/family/tag)
            save_json(root/'stats'/f'{name}.json',s)
            save_json(pdf_location(root,name).with_suffix('.json'),dict(p,reused_pilot=True))
        print('Reused verified pilot sweep:',name,flush=True)

def main():
    require_compute()
    mode,root= sys.argv[1],Path(sys.argv[2])
    directories(root)
    if mode=='pilot':
        pilot(root)
    elif mode=='adopt':
        adopt_pilot(root)
    elif mode=='audit':
        audit(root,sample_index(),293399980,int(sys.argv[3]))
    elif mode=='run':
        workers=int(sys.argv[3])
        index=int(sys.argv[4])
        model=context()
        for entry in allocation(sample_index())[index]:
            apply_one(entry,root,model,workers)
    else:
        raise ValueError(mode)


if __name__=='__main__':
    main()
