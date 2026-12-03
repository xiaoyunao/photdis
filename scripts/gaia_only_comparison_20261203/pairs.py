"""Freeze paired IDs, design weights, spatial blocks and cells without reading new PDF values."""
import json
import numpy as np
from project_tiles import OUT,PHY,require_compute,sha,atomic_npz,save_json
from photdis_closeout_common import read
from unified_sample_population import phase_group
from models import CFG,digest


def run():
    require_compute()
    root=OUT/'pairs';root.mkdir(exist_ok=True)
    freeze=json.loads((OUT/'freeze.json').read_text()); receipts={}
    for role,rec in freeze['roles'].items():
        p=read(OUT/'rosters'/f'{role}.npz');n=len(p['ls_id']);allrows=np.ones(n,bool)
        support={}
        for model in CFG['model_pool_schema']:
            path=OUT/'predictions'/role/f'{model}.npz'
            stamp=json.loads(path.with_suffix('.json').read_text())
            assert stamp['sha256']==sha(path) and stamp['roster']==rec['sha256'] and stamp['n']==n
            assert stamp['model']==sha(OUT/'models'/f'{model}.json')
            support[model]=read(path,('ls_id','supported'))
        for v in support.values():np.testing.assert_array_equal(v['ls_id'],p['ls_id'])
        support={k:v['supported'] for k,v in support.items()}
        support.update({key:allrows for key in ('G','H','K','K_population_G_space')})
        if role.endswith(('fields','clusters')):
            ad=PHY.parent/'advisor_comparison_20261201'
            old=read(ad/'predictions'/role/'CM.npz',('ls_id','supported'))
            i=p['original_row'];np.testing.assert_array_equal(old['ls_id'][i],p['ls_id']);support['CM']=old['supported'][i]
            if role.endswith('fields'):
                z=read(ad/'scores'/role/'production_C.npz',('ls_id','shells'))
                np.testing.assert_array_equal(z['ls_id'][i],p['ls_id'])
                support['production_C']=np.isfinite(z['shells'][i]).all(1)
        support['W1_route']=support['Gaia-CM10']|(p['w1']&support['Gaia-W1CM10'])
        pairs=[*CFG['contrasts'],('W1_route','Gaia-CM10')]
        if role.endswith('fields'):pairs.append(('Gaia-CM10','production_C'))
        if role.endswith('clusters'):pairs.extend([('K','G'),('K_population_G_space','G'),('K','K_population_G_space'),('K','Gaia-CM10')])
        if role in ('faint','E-COSMOS','ELAIS-N1'):pairs.append(('G','H'))
        output={};details=[]
        for a,b in pairs:
            if b not in support or a not in support:continue
            target=p['w1'] if a.startswith('Gaia-W') else allrows
            good=target&support[a]&support[b];ix=np.flatnonzero(good)
            key=a+'__'+b;output[key]=ix
            row=dict(pair=key,requested=int(target.sum()),common=len(ix),id_sha256=digest(p['ls_id'][ix]),
                 weight_sha256=digest(p['weight'][ix]),block_sha256=digest(p['sky_block'][ix]))
            if role.endswith('fields'):
                valid=good&(p['chosen']>=0)
                cells=np.c_[p['chosen'],p['north'],phase_group(p),np.digitize(p['common_observed_r'],[18,20])]
                groups,counts=np.unique(cells[valid],axis=0,return_counts=True)
                row['cells_n_ge32']=groups[counts>=32].astype(int).tolist()
            details.append(row)
        path=root/f'{role}.npz';atomic_npz(path,**output)
        receipts[role]=dict(roster=rec['sha256'],sha256=sha(path),pairs=details)
    save_json(root/'complete.json',dict(roles=receipts,configuration=sha(OUT/'freeze.json')))


if __name__=='__main__':run()
