"""Recover individual astrometric cut counts omitted by the compact signed-quality cache."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time
import fitsio
import numpy as np
from photdis.gaia import _decode_boolean
from project_tiles import OUT,S,require_compute,save_json
from unified_sample_references import GAIA_ROOT
from unified_sample_training_pool import index
from v2_0_common import csv_rows

RAW=('SOURCE_ID','ASTROMETRIC_PARAMS_SOLVED','RUWE','VISIBILITY_PERIODS_USED','DUPLICATED_SOURCE','IN_QSO_CANDIDATES','IN_GALAXY_CANDIDATES')


def inspect(tile):
    pixel=tile['pixel']; start=time.monotonic()
    with np.load(S/'references/gaia_tiles'/f'{pixel:05d}.npz') as t:
        with fitsio.FITS(str(GAIA_ROOT/f'healpix-{pixel:05d}.fits')) as hdus:
            a=hdus[1].read(columns=list(RAW))
        order=np.argsort(a['SOURCE_ID'],kind='stable')
        ii=index(a['SOURCE_ID'][order],t['source_id'])
        if (ii<0).any():raise ValueError(pixel)
        a=a[order[ii]]
        finite=np.isfinite(t['parallax'])&np.isfinite(t['parallax_error'])&(t['parallax_error']>0)
        signed=np.ones(len(ii),bool)
        flags=[('position',t['position_ok']),('finite_positive_error',finite),('astrometric_solution',np.isin(a['ASTROMETRIC_PARAMS_SOLVED'],[31,95])),
               ('RUWE',(a['RUWE']>0)&(a['RUWE']<1.4)),('visibility',a['VISIBILITY_PERIODS_USED']>=9),
               ('unique_source',~_decode_boolean(a['DUPLICATED_SOURCE'],'DUPLICATED_SOURCE')),('zpt_domain_and_value',np.isfinite(t['zpt'])),
               ('stellar_veto',~(_decode_boolean(a['IN_QSO_CANDIDATES'],'QSO')|_decode_boolean(a['IN_GALAXY_CANDIDATES'],'galaxy')))]
        count={'matched':len(ii),'original_raw_rows':len(order)}
        for name,flag in flags:
            count['single_fail_'+name]=int((~flag).sum());count['incremental_fail_'+name]=int((signed&~flag).sum())
            signed &=flag
            count['pass_after_'+name]=int(signed.sum())
        np.testing.assert_array_equal(signed,t['signed_quality'])
        count['single_fail_NSS']=int((t['non_single_star']!=0).sum());count['incremental_fail_NSS']=int((signed&(t['non_single_star']!=0)).sum())
        s=t['parallax_corrected'].astype(float)/np.hypot(t['parallax_error'].astype(float),.015)
        for k in [10,15,20]:
            count[f'original_geometry{k}']=int((signed&(t['non_single_star']==0)&(s>=k)).sum())
    return dict(counts=count,seconds=time.monotonic()-start,pixel=pixel)


def run(pilot,workers):
    require_compute()
    dest=OUT/'gaia_quality';dest.mkdir(exist_ok=True)
    entries=[e for e in json.loads((S/'references/gaia_sources.json').read_text())['tiles'] if e['matches']]
    todo=[e for e in entries if not (dest/f"{e['pixel']:05d}.json").exists()]
    if pilot:todo=sorted(todo,key=lambda e:e['matches'])[::max(1,len(todo)//12)][:12]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for r in pool.map(inspect,todo,chunksize=4):
            save_json(dest/f"{r['pixel']:05d}.json",r)
    if not pilot:
        counts=Counter()
        for e in entries:counts.update(json.loads((dest/f"{e['pixel']:05d}.json").read_text())['counts'])
        assert counts['matched']==147679603 and counts['pass_after_stellar_veto']==107989533
        csv_rows(OUT/'astrometry_cut_counts.csv',[dict(gate=k,n=v) for k,v in counts.items()])
    else:
        info=[json.loads((dest/f"{e['pixel']:05d}.json").read_text()) for e in todo]
        print('pilot tile seconds:',[round(x['seconds'],3) for x in info],flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--pilot',action='store_true');ap.add_argument('--workers',type=int,default=4)
    args=ap.parse_args();run(args.pilot,args.workers)
