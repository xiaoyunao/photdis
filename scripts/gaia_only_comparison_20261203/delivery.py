"""Bind the completed comparison tables to frozen rosters, six fits and verified PDFs."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from project_tiles import OUT,PHY,require_compute,sha,save_json
from models import CFG,CONFIG
from photdis_advisor_statistics import CHANNELS,M_NAMES,P_NAMES
from photdis_closeout_common import read

T=OUT/'tables'


def doc(path):
    return json.loads(path.read_text())


def collect(roles,suffix,dest):
    items=[]
    for name in roles:
        path=T/f'{name}_{suffix}.csv.gz'
        q=pd.read_csv(path);q['role']=name;items.append(q)
    pd.concat(items,ignore_index=True).to_csv(T/dest,index=False)


def run():
    require_compute()
    freeze=doc(OUT/'freeze.json');roles=list(freeze['roles'])
    records={n:doc(OUT/'models'/f'{n}.json') for n in CFG['model_pool_schema']}
    for pair in [('Gaia-C10','Gaia-CM10'),('Gaia-C20','Gaia-CM20'),('Gaia-Wopt10','Gaia-W1CM10')]:
        a,b=(records[k] for k in pair)
        for field in ('identity_sha256','LSID_sha256','target_sha256','training_n'):assert a[field]==b[field]
    timings=[]; verified_pdf_rows=0
    for k,r in records.items():
        timings.append(dict(model=k,stage='fit',role='training',n=r['training_n'],seconds=r['seconds'],job=r['job'],peak_rss_KiB=r['peak_rss_KiB']))
        pool=CFG['model_pool_schema'][k][0]
        want=freeze['training'][{'g10':'n','g20':'g20','w10':'w10'}[pool]]
        assert want==r['training_n'] and type(r['forest']['max_features']) is int and r['forest']['max_features']==1
        for role,entry in freeze['roles'].items():
            receipt=doc(OUT/'predictions'/role/f'{k}.json')
            assert receipt['n']==entry['n'] and receipt['roster']==entry['sha256']
            data=OUT/'predictions'/role/f'{k}.npz'
            assert sha(data)==receipt['sha256'] and receipt['model']==sha(OUT/'models'/f'{k}.json')
            with np.load(data) as z:
                row=z['row'];m=z['mass'];mu=z['mu'];edges=z['mu_edges']
                np.testing.assert_array_equal(row,np.flatnonzero(z['supported']))
                assert (z['TYPE']==b'PSF').all() and len(row)==receipt['supported']
                assert not np.any(z['supported']&~z['asked'])
                assert np.isfinite(mu).all() and (np.diff(mu,axis=1)>=0).all()
                assert np.isfinite(m).all() and (m>=0).all() and (np.diff(edges,axis=1)>0).all()
                np.testing.assert_allclose(m.sum(axis=1,dtype=float),1,atol=1.e-7)
                verified_pdf_rows+=len(row)
            timings.append(dict(model=k,stage='apply',role=role,n=receipt['n'],asked=receipt['asked'],supported=receipt['supported'],
                                seconds=receipt['seconds'],job=receipt['job']))
    pd.DataFrame(timings).to_csv(T/'model_stage_cost.csv',index=False)
    save_json(T/'model_receipts.json',records)
    protocols=doc(OUT/'pairs/complete.json')
    save_json(T/'roles_and_overlap.json',dict(**freeze,pair_freeze=protocols,source=sha(OUT/'freeze.json'),
            role_exclusions='both Gaia and LS train/evaluation intersections empty, verified before prediction; sky role 1 only'))
    save_json(T/'selection_config.json',dict(protocol=CFG,disputed=doc(OUT/'gaia_index.json'),input_version=CFG['science_baseline']))
    fields=['development_fields','fixed_review_fields']
    collect(fields+(['gaia_topup'] if 'gaia_topup' in roles else []),'field','paired_field_statistics.csv')
    collect(fields,'cells','field_cells.csv.gz')
    collect(fields,'channel_overlap','reference_channel_overlap.csv')
    collect(['development_clusters','fixed_review_clusters'],'clusters','cluster_statistics.csv')
    collect(roles,'support','support_and_w1_coverage.csv')
    collect(['faint','ELAIS-N1','E-COSMOS'],'faint','faint_and_deep.csv')
    decisions={role:doc(T/f'{role}_decision.json') for role in fields}
    for role in fields:
        frozen={q['pair']:q for q in protocols['roles'][role]['pairs']}
        cells=pd.read_csv(T/f'{role}_cells.csv.gz')
        for result in decisions[role]:
            key=result['selection']
            expected={tuple(v) for v in frozen[key]['cells_n_ge32']}
            scored=cells[(cells['selection']==key)&cells['global_cell']]
            actual={(CHANNELS.index(v.reference),int(v.hemisphere=='north'),P_NAMES.index(v.population),M_NAMES.index(v.magnitude))
                    for v in scored.itertuples()}
            assert expected==actual and len(actual)==int(result.get('global_cells',0)),key
            assert result['gate_status'] in ('unresolved','pass','fail')
    save_json(T/'decision.json',dict(fields=decisions,registered_contrasts=CFG['contrasts'],fixed_review_history=CFG['fixed_review'],
              subset='same-source fixed roles; W1 route fallback uses Gaia-CM10 on supported optical inputs',
              full_catalog_recomputed=False,science_baseline=CFG['science_baseline']))
    n=sum(r['training_n'] for r in records.values())
    save_json(T/'validation.json',dict(fits=len(records),training_rows_across_fits=n,all_pairs_same_labels=True,
          registered_cells_match_scored_cells=True,all_pdf_receipts_matched=True,normalized_pdf_rows=verified_pdf_rows,role_counts={k:v['n'] for k,v in freeze['roles'].items()},
          physical_bright=doc(OUT/'bright/complete.json'),parent=doc(T/'census_check.json')['parent']))


if __name__=='__main__':run()
