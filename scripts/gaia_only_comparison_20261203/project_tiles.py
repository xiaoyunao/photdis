"""Make one compact Gaia-key index for sample joins, retaining all disputed positions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import os
import time
import numpy as np
from photdis.stage1 import require_compute
from v2_0_common import atomic_npz, sha, save_json
from unified_sample_scan import DATA_ROOT

OUT = DATA_ROOT/'gaia_only_comparison_20261203'
S = DATA_ROOT/'unified_sample_20261127'
PHY = DATA_ROOT/'physical_priors_20261202'
KEYS = ('ls_id','source_id','position_ok','signed_quality','non_single_star','parallax',
        'parallax_corrected','parallax_error','zpt')


def tile(entry):
    path = S/'references/gaia_tiles'/f"{entry['pixel']:05d}.npz"
    if sha(path) != entry['sha256']:
        raise ValueError(path)
    with np.load(path) as a:
        c, e = a['parallax_corrected'].astype(float), a['parallax_error'].astype(float)
        good = a['signed_quality'] & (a['non_single_star']==0) & (e>0)
        keep = (good & (c >= 10*np.hypot(e,.015))) | ~a['position_ok']
        if not (a['TYPE']==b'PSF').all():
            raise ValueError(path)
        return {k:a[k][keep] for k in KEYS}


def run(bench):
    require_compute()
    OUT.mkdir(exist_ok=True)
    entries = json.loads((S/'references/gaia_sources.json').read_text())['tiles']
    entries = [x for x in entries if x['matches']]
    if bench:
        # Interleave disjoint, equal-sized samples and reverse order on the second pass.
        batch = sorted(entries,key=lambda v:v['matches'])[len(entries)//2:][:64]
        times = []
        for n, test in ((1,batch[::2]),(4,batch[1::2]),(4,batch[::2]),(1,batch[1::2])):
            t=time.monotonic()
            with ThreadPoolExecutor(n) as pool:
                list(pool.map(tile,test))
            times.append(dict(workers=n,rows=sum(v['matches'] for v in test),seconds=time.monotonic()-t))
        save_json(OUT/'tile_benchmark.json',times)
        print(times)
        return
    path = OUT/'gaia_index.npz'
    if path.exists():
        raise FileExistsError(path)
    with ThreadPoolExecutor(int(os.environ.get('GAIA_WORKERS','4'))) as pool:
        parts=list(pool.map(tile,entries))
    cat={k:np.concatenate([p[k] for p in parts]) for k in KEYS}
    del parts
    order=np.argsort(cat['ls_id'])
    if np.any(np.diff(cat['ls_id'][order])<=0) or len(np.unique(cat['source_id']))!=len(order):
        raise ValueError('Non-unique identity')
    atomic_npz(path,**{k:v[order] for k,v in cat.items()})
    save_json(OUT/'gaia_index.json',dict(rows=len(order),position_failed=int((~cat['position_ok']).sum()),
              sha256=sha(path),tiles=len(entries),input_sha256=sha(S/'references/gaia_sources.json')))
    print(path,len(order))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--benchmark',action='store_true')
    run(ap.parse_args().benchmark)
