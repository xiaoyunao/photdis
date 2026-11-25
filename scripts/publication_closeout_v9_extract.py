#!/usr/bin/env python3
"""Inspect existing release files and export a fixed production sample on compute."""
import csv
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from astropy.io import fits
import healpy as hp
from photdis.stage1 import require_compute
from v2_1_near import ROOT,sha,save_json,csv_rows,atomic_npz,load
from final_science_catalog import indices
from v3_9_unified import owner_rows

OUT=ROOT/'data/publication_closeout_v9'


def main():
    require_compute()
    OUT.mkdir(parents=True,exist_ok=True)
    release=ROOT/'data/v3_final/release'
    parts,overrides,inputs=indices()
    record=json.loads((release/'complete.json').read_text())
    for name,digest in record['outputs'].items():
        assert sha(release/name)==digest,name
    expected={}
    roles={}
    for part in parts:
        for kind in ('photo','state','pdf'):
            key=part[kind+'_file']
            if key:
                h=part[kind+'_sha256']
                assert key not in expected or expected[key]==h
                expected[key]=h
                roles.setdefault(key,set()).add(kind)
    def inspect(item):
        key,h=item
        path=ROOT/key
        stat=path.stat()
        return dict(path=key,role='+'.join(sorted(roles[key])),format='NPZ',bytes=stat.st_size,
                    mtime_ns=stat.st_mtime_ns,sha256=h,hash_basis='frozen source receipt',
                    exists=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        files=list(pool.map(inspect,expected.items()))
    csv_rows(OUT/'files.csv',files)
    csv_rows(OUT/'partitions.csv',[dict(partition_id=i,**p) for i,p in enumerate(parts)])
    selected=[]
    for region in ('south_v35','south_faint','north','south_low'):
        target=max((p for p in parts if p['region']==region),key=lambda x:int(x['owned_pdf_rows']))
        selected.append(target)
    rows=[]; source_hashes={}
    with fits.open(release/'photdis-dr11-core-v3-final.1.fits',memmap=True) as hdus:
        core=hdus[1].data
        for part in selected:
            photo=load(ROOT/part['photo_file'])
            pdf=load(ROOT/part['pdf_file'])
            frozen=part['region']=='south_v35'
            own,_=owner_rows(part['side'],photo,overrides,frozen=frozen)
            status=np.full(len(own),3) if frozen else load(ROOT/part['state_file'])['state']
            qrows=np.arange(len(own)) if frozen else pdf['photo_row']
            matches=np.full(len(own),-1,dtype=int)
            matches[qrows]=np.arange(len(qrows))
            bins=photo.get('observed_r',photo.get('r'))
            selected_rows=[]
            for state in np.unique(status[own]):
                for lo,hi in ((-99,18),(18,20),(20,21),(21,22),(22,23)):
                    use=np.flatnonzero(own&(status==state)&(bins>=lo)&(bins<hi))
                    use=use[np.argsort(photo['ls_id'][use],kind='stable')[:2]]
                    selected_rows.extend(use)
            for row in selected_rows:
                identity=photo['ls_id'][row]
                where=np.searchsorted(core['LS_ID'],identity)
                core_row=where if where<len(core) and core['LS_ID'][where]==identity else None
                region_side='north' if part['side']=='north' else 'south'
                area=load(ROOT/f'data/final_science/area/{region_side}/area.npz')['effective_deg2']
                pix=hp.ang2pix(16,photo['RA'][row],photo['DEC'][row],lonlat=True,nest=True)
                latitude=0 if part['region']=='south_low' else 1
                entry=dict(ls_id=identity,TYPE=photo['TYPE'][row],RA=photo['RA'][row],DEC=photo['DEC'][row],
                    region=part['region'],state=status[row],GRZ_ROW_STATE=7 if frozen else photo['row_state'][row],
                    SCIENCE_TIER=int(core['SCIENCE_TIER'][core_row]) if core_row is not None else 0,
                    observed_r=bins[row],area_pixel_nest16=pix,area_unmasked_deg2=area[latitude,1,pix],
                    has_pdf=matches[row]>=0,photo_row=row,source_file=part['photo_file'],pdf_file=part['pdf_file'])
                if matches[row]>=0:
                    k=matches[row];assert pdf['ls_id'][k]==identity
                    entry.update({name:pdf[name][k] for name in
                        ('qrf_mu_edges','qrf_mu_mass','qrf_quantiles_kpc','qrf_bins')})
                rows.append(entry)
            for kind in ('photo','state','pdf'):
                key=part[kind+'_file']
                if key:
                    source_hashes[key]=sha(ROOT/key)
                    assert source_hashes[key]==part[kind+'_sha256']
    count=max(len(x.get('qrf_mu_mass',[])) for x in rows)
    arrays={}
    for key in rows[0]:
        if key.startswith('qrf_'):
            continue
        arrays[key]=np.array([x[key] for x in rows])
    # Per-source grids differ in length across the native models, pad zero-mass intervals.
    for key,size in [('qrf_mu_edges',count+1),('qrf_mu_mass',count),
                     ('qrf_quantiles_kpc',5),('qrf_bins',6)]:
        a=np.zeros((len(rows),size))
        for j,row in enumerate(rows):
            if key in row:
                values=row[key];a[j,:len(values)]=values
                if key=='qrf_mu_edges':
                    a[j,len(values):]=values[-1]+np.arange(1,size-len(values)+1)*.1
            elif key=='qrf_mu_edges':
                a[j]=np.arange(size)*.1
        arrays[key]=a
    atomic_npz(OUT/'real_sources.npz',**arrays)
    for key in ('north','south'):
        import shutil
        shutil.copyfile(ROOT/f'data/final_science/area/{key}/area.npz',OUT/f'area_{key}.npz')
    totals=Counter()
    for f in files:totals[f['role']]+=f['bytes']
    save_json(OUT/'inventory.json',dict(inputs=inputs,production_receipt=sha(release/'complete.json'),
        source_content_hash_check=source_hashes,release_files=[
            dict(path=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in release.iterdir() if p.is_file()],
        bytes_by_role=dict(totals),file_count=len(files),partitions=len(parts),
        rows=sum(int(p['owned_rows']) for p in parts),pdfs=sum(int(p['owned_pdf_rows']) for p in parts),
        output_hashes={p.name:sha(p) for p in OUT.glob('*') if p.is_file() and p.name!='inventory.json'}))
    print('Sample',len(rows),'files',len(files),'bytes',dict(totals),flush=True)


if __name__=='__main__':main()
