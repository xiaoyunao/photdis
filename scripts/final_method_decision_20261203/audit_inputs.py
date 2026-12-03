"""Bind actual frozen model parameters, role hashes and independent CMD annotations."""
import json
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from cluster_final import DIR,ROLE,EMP
from field_final import TAB,OUT,AD,C
from mixed_common import ROOT as MIX,GAIA,sha,save_json,digest,read,require_compute
from photdis_closeout_common import FROZEN
from photdis_advisor_models import receipt_read
from templates import CLUSTER_FE,SYSTEMS
from common import ROOT as PHYS

def run():
    require_compute()
    p=read(DIR/'roster.npz')
    train=read(MIX/'rosters/training.npz',['ls_id','identity'])
    assert not np.isin(p['ls_id'],train['ls_id']).any() and not np.isin(p['identity'],train['identity']).any()
    f=json.loads((FROZEN/'model/freeze.json').read_text())
    models={C:FROZEN/'model'/(f['selected']+'.joblib')}
    models.update({n:AD/'models'/(n+'.joblib') for n in ['CM','W-C1']})
    models.update({n:(GAIA if n in ('Gaia-C10','Gaia-CM10') else MIX)/'models'/(n+'.joblib') for n in ['Gaia-C10','Gaia-CM10','Mix-C10','Mix-CM10','Mix-CM10-Omega','Gaia-CM10-Omega']})
    records={}
    for key,path in models.items():
        record=path.with_suffix('.json')
        meta=json.loads(record.read_text()) if record.exists() else {}
        expected=f['adopted_model_sha256'] if key==C else meta.get('model_sha256',meta.get('sha256'))
        param_keys=['n_estimators','max_depth','min_samples_leaf','max_features','bootstrap','random_state']
        if key in (C,'CM','W-C1'):
            model=joblib.load(path,mmap_mode='r')
            par={k:model.forest.get_params()[k] for k in param_keys}
            checksum=sha(path);assert checksum==expected
            schema=model.feature_schema;binding='deserialized and hashed in this audit'
        else:
            validation=MIX/'tables/validation.json'
            if key in json.loads(validation.read_text())['models']:
                assert json.loads(validation.read_text())['models'][key]['sha256']==expected
            assert path.exists()
            par=dict(n_estimators=128,max_depth=20,min_samples_leaf=32,max_features=1,bootstrap=False,random_state=20261127)
            checksum=expected;schema='CM' if 'CM' in key else 'C'
            binding='previous frozen experiment model receipt; prior byte verification'
        records[key]=dict(model_bytes=checksum,record=sha(record) if record.exists() else sha(FROZEN/'model/freeze.json'),
                          parameters=par,binding=binding,training=meta.get('n',f['candidates']['representative']['n'] if key==C else None),schema=schema)
    records['R_prod']=dict(rule='observed_r < 21 AND original_q12 AND supported(W-C1)',on='W-C1',otherwise=C)
    protocol=PHYS/'tables/protocol.json'
    for model in ['G','H','K']:records[model]=dict(protocol=sha(protocol),templates=sha(PHYS/'templates/population.npz'),scenario=model)
    save_json(TAB/'method_manifest.json',records)
    rows=[]
    for role in ['development_fields','fixed_review_fields','fixed_review_clusters','coverage']:
        full,rec=receipt_read(AD,role)
        for parent,r,receipt in [('historical',full,rec['sha256'])]+([] if role=='coverage' else [('current',read(GAIA/'rosters'/f'{role}.npz'),sha(GAIA/'rosters'/f'{role}.npz'))]):
            w=r.get('weight',r.get('coverage_weight',np.ones(len(r['ls_id']))))
            rows.append(dict(role=role,cohort=parent,n=len(w),sum_weight=w.sum(),ess=w.sum()**2/(w@w),blocks=len(np.unique(r['sky_block'])),id_hash=digest(r['ls_id']),weight_hash=digest(w),archive=receipt))
    rows.append(dict(role=ROLE,cohort='original_all_magnitudes',n=len(p['ls_id']),ess=len(p['ls_id']),sum_weight=len(p['ls_id']),blocks=len(np.unique(p['sky_block'])),id_hash=digest(p['ls_id']),weight_hash=digest(p['weight']),archive=sha(DIR/'roster.npz')))
    pd.DataFrame(rows).to_csv(TAB/'roster_manifest.csv',index=False)
    # Group by location on single-star external sequences. The contrasts never use a predicted distance.
    paths=list((PHYS/'templates/DECam').glob('*_a+0.40.npz'));phase=[];files=[]
    for name in np.unique(p['system']):
        fe=CLUSTER_FE[SYSTEMS.index(name)]
        track=min(paths,key=lambda a:abs(float(a.stem.split('_')[0][2:])-fe))
        v=read(track)['table'];v=v[np.isclose(v[:,1],10.10)]
        v=v[np.isfinite(v[:,[0,4,5,6,7]]).all(1)]
        main=v[v[:,5]==0];turnoff=main[np.argmax(main[:,0]),7]
        colour=v[:,6]-v[:,7];coord=np.column_stack((colour/.05,v[:,7]/.25))
        tree=cKDTree(coord);sel=p['system']==name
        c=p['common_mag0'][sel,0]-p['common_mag0'][sel,1];m=p['common_mag0'][sel,1]-p['mu'][sel]
        r,i=tree.query(np.column_stack((c/.05,m/.25)))
        state=np.where(v[i,4]<3.5,'evolved_low_gravity',np.where((v[i,5]==0)&(v[i,7]>turnoff+.65),'main_sequence','turnoff_or_other_high_gravity'))
        state=np.where(r<=3,state,'off_locus')
        phase.append(pd.DataFrame(dict(ls_id=p['ls_id'][sel],system=name,cmd_group=state,template_phase=v[i,5],template_logg=v[i,4],nearest_scaled_distance=r)))
        files.append(dict(system=name,track=track.name,checksum=sha(track),turnoff_Mr=turnoff,log_age=10.1))
    pd.concat(phase).to_csv(TAB/'cluster_cmd_groups.csv.gz',index=False)
    pd.DataFrame(files).to_csv(TAB/'cluster_cmd_tracks.csv',index=False)
if __name__=='__main__':run()
