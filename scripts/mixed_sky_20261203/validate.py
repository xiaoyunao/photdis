"""Bind results to actual model bytes, rosters, normalized probability and scoring tables."""
import json
import joblib
import numpy as np
import pandas as pd
from mixed_common import *
from model_job import model_path
def run():
    require_compute()
    f=json.loads((ROOT/'freeze.json').read_text());proto=sha(PROTOCOL)
    assert f['protocol']==proto and f['training_sha']==sha(ROOT/'rosters/training.npz')
    g=read(GAIA/'rosters/training.npz',['ls_id','identity','label_Mg','common_mag0','label_mu','label_sigma_mu','TYPE'])
    m=read(ROOT/'rosters/training.npz',[*g,'label_source'])
    n=f['gaia_n'];assert n==len(g['ls_id'])
    for k in g:np.testing.assert_array_equal(g[k],m[k][:n])
    assert (m['label_source'][:n]==0).all() and (m['label_source'][n:]>0).all() and np.all(m['TYPE']==b'PSF')
    assert len(np.unique(m['identity']))==len(np.unique(m['ls_id']))==f['n']
    scans=[];records={}
    for name in BASES+SKY:
        path=model_path(name);record=json.loads(path.with_suffix('.json').read_text());records[name]=record
        assert record['sha256']==sha(path) and record['identity']==digest((g if name.startswith('Gaia') else m)['identity'])
        assert record['target']==digest((g if name.startswith('Gaia') else m)['label_Mg'])
        model=joblib.load(path,mmap_mode='r');params=model.forest.get_params()
        assert params['n_estimators']==128 and params['min_samples_leaf']==32 and params['max_depth']==20
        assert type(params['max_features']) is int and params['max_features']==1 and not params['bootstrap'] and params['random_state']==20261127
        assert np.allclose(np.diff(model.edges),.1)
        record['forest_parameters']=params;record['Mg_grid']=[model.edges[0],model.edges[-1],model.bin_width]
        record['features']=['g-r','r-z']+(['g0'] if 'CM' in name else [])+(['nx','ny','nz'] if name in SKY else [])
        assert model.forest.n_features_in_==len(record['features'])
        del model
    for role in rolelist():
        p=roster(role);nr=len(p['ls_id'])
        assert (p['TYPE']==b'PSF').all() and not np.isin(p['ls_id'],m['ls_id']).any() and not np.isin(p['identity'],m['identity']).any()
        for name in BASES+SKY:
            dest=ROOT/'predictions'/role/f'{name}.npz';meta=json.loads(dest.with_suffix('.json').read_text())
            assert meta['sha256']==sha(dest) and meta['model']==sha(model_path(name).with_suffix('.json'))
            z=read(dest);i=z['row'];np.testing.assert_array_equal(z['ls_id'],p['ls_id']);np.testing.assert_array_equal(np.flatnonzero(z['supported']),i)
            assert (z['mass']>=0).all() and np.isfinite(z['mass']).all() and (np.diff(z['mu_edges'],axis=1)>0).all() and (np.diff(z['mu'],axis=1)>=0).all()
            np.testing.assert_allclose(z['mass'].sum(1,dtype=float),1,atol=2e-7)
            if name in SKY:
                parent=name.removesuffix('-Omega');source=(GAIA if name.startswith('Gaia') and role!='GD-1' else ROOT)/'predictions'/role/f'{parent}.npz'
                np.testing.assert_array_equal(i,read(source,['row'])['row'])
            scans.append(dict(role=role,model=name,n=nr,supported=len(i),ids=meta['ids'],sha256=meta['sha256'],model_file=records[name]['sha256']))
    req=[]
    for stage in ('cache','factor','sky'):
        for role in ('development_fields','fixed_review_fields'):
            path=ROOT/f'{stage}_{role}_pairs.npz';p=roster(role);pairs=read(path)
            np.testing.assert_array_equal(pairs['ls_id'],p['ls_id']);np.testing.assert_array_equal(pairs['weight'],p['weight'])
            df=pd.read_csv(TAB/f'{stage}_{role}_domains.csv.gz')
            for row in df.itertuples():
                ix=pairs[row.pair];assert row.ls_id==digest(p['ls_id'][ix]) and row.weight==digest(p['weight'][ix])
            req.append(dict(stage=stage,role=role,contrasts=len(df),sha256=sha(path)))
    pd.DataFrame(scans).to_csv(TAB/'prediction_manifest.csv',index=False)
    assert len(list((ROOT/'leaf_members').glob('*.npz')))==256
    me=json.loads((ROOT/'mechanism.json').read_text());assert me['reconstruction_verified'] and 20<=me['targets']<=50
    save_json(TAB/'validation.json',dict(protocol=proto,freeze=sha(ROOT/'freeze.json'),scientific_base='d7125fb37b20c2b790be66a37081230bb0fcdc42',models=records,forecasts=len(scans),normalized=sum(row['supported'] for row in scans),rosters=len(rolelist()),paired_sources=req,leaf_reconstructions=256,diagnostic_targets=me['targets'],all_gaia_labels_and_photometry_identical=True))
if __name__=='__main__':run()
