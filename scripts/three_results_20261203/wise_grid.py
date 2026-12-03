"""Join MIST v2.5 W1 to the exact optical evolutionary and binary grid."""
from io import BytesIO
import tarfile

import numpy as np

from inputs import OUT, PHY
from mixed_common import require_compute, atomic_npz, save_json, sha
from templates import AGES, build

URL = 'https://mist.science/data/tarballs_v2.5/isos/WISE.txz'
ZEROS = 'https://mist.science/BC_tables/zeropoints.txt'


def extract():
    require_compute()
    base=OUT/'templates'
    dest=base/'nodes'
    dest.mkdir(exist_ok=True)
    columns=['EEP','log10_isochrone_age_yr','initial_mass','star_mass','log_g','phase','WISE_W1']
    zero=next(row.split() for row in (base/'zeropoints.txt').read_text().splitlines()
              if row.split()[:1]==['WISE_W1'])
    assert zero[1]=='Vega'
    vega_to_ab=float(zero[3])
    assert abs(vega_to_ab-2.665543)<1e-6
    needed={path.name for path in (PHY/'templates/DECam').glob('*.npz')}
    found=set()
    headers=set()
    with tarfile.open(base/'WISE.txz','r|xz') as arc:
        for member in arc:
            if not member.isfile() or 'vvcrit0.0_full.iso.' not in member.name:
                continue
            stream=arc.extractfile(member)
            header=[stream.readline() for _ in range(10)]
            assert b'2.5' in header[0]
            hdr=header[2].decode().strip()
            if 'Vega' not in hdr and 'AB' not in hdr:
                raise ValueError(hdr)
            headers.add(hdr)
            _,_,fe,alpha,rotation=map(float,header[5][1:].split())
            assert rotation==0
            key=f'fe{fe:+.2f}_a{alpha:+.2f}.npz'
            if key not in needed:
                continue
            assert key not in found,key
            blocks=[]
            last=len(AGES)
            for line in stream:
                if not line.startswith(b'# number of EEPs'):
                    continue
                n=int(line.split(b'=')[1].split()[0])
                stream.readline()
                labels=stream.readline().decode().lstrip('# ').split()
                first=stream.readline()
                age=float(first.split()[1])
                lines=[stream.readline() for _ in range(n-1)]
                if np.min(abs(AGES-age))<1.e-5:
                    a=np.loadtxt(BytesIO(first+b''.join(lines)),usecols=[labels.index(x) for x in columns],ndmin=2)
                    if 'Vega' in hdr:
                        a[:,6]+=vega_to_ab
                    blocks.append(a)
                    last-=1
                    if not last:
                        break
            assert last==0,(key,last)
            atomic_npz(dest/key,table=np.vstack(blocks))
            found.add(key)
    assert found==needed
    save_json(base/'wise_archive.json',dict(url=URL,sha256=sha(base/'WISE.txz'),zeropoints=ZEROS,
             zeropoint_sha256=sha(base/'zeropoints.txt'),vega_to_ab=vega_to_ab,
             legacy_survey_flux_system='AB nanomaggies',legacy_survey_vega_to_ab=2.699,model_headers=sorted(headers),
             matched_chemistries=len(found)))
    print('Read and converted',len(found),'WISE isochrones',sorted(headers),flush=True)
    build(w1_nodes=dest,destination=base/'population_w1.npz')


if __name__=='__main__':
    extract()
