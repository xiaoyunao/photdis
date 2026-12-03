"""Reconcile frozen raw, matched, eligible and fitted counts without overlapping denominators."""
import json
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
def run():
    m=ROOT/'manifests';out=m/'mixed_sky_20261203';registry=m/'unified_sample_20261127/references'
    load=lambda p:json.loads(p.read_text())
    f=load(out/'freeze.json');old=load(m/'gaia_only_comparison_20261203/freeze.json')['training']
    vac=load(registry/'spectra_sources.json');match=load(registry/'spectra_matches.json');keys=load(registry/'positionless_gaia.json')['outputs']
    transfer=pd.read_csv(out/'label_transitions.csv')
    clean=transfer[(transfer.old>0)&(transfer.new==0)].n.sum()
    transfer.loc[(transfer.old==0)&(transfer.new==0),'n']=old['g20']
    transfer=pd.concat([transfer,pd.DataFrame([dict(old=-1,new=0,n=old['n']-old['g20']-clean)])],ignore_index=True)
    assert transfer.n.sum()==f['n'] and transfer.groupby('new').n.sum().to_list()==f['source_counts']
    transfer.to_csv(out/'all_label_transitions.csv',index=False)
    rows=[];flow=pd.read_csv(out/'spectral_flow.csv')
    for j,k in enumerate(['specdis','spdist'],1):
        lab=['Gaia','SpecDis','SPDist'][j]
        for name,n in vac['counts'][k].items():rows.append(dict(channel=lab,stage='source_'+name,n=n))
        for name,n in match['counts'][k].items():rows.append(dict(channel=lab,stage='match_'+name,n=n))
        for name,n in keys[k].items():
            if name!='sha256':rows.append(dict(channel=lab,stage='positionless_'+name,n=n))
        row=vac['counts'][k]
        rows.append(dict(channel=lab,stage='positionless_without_key',n=row['raw']-row['with_position']-keys[k]['positionless_with_key']))
        rows.append(dict(channel=lab,stage='positionless_key_no_unique_candidate',n=keys[k]['positionless_with_key']-keys[k]['unique_gaia_candidate']))
        rows.append(dict(channel=lab,stage='positionless_candidate_not_admitted',n=keys[k]['unique_gaia_candidate']-keys[k]['admitted']))
        rows.append(dict(channel=lab,stage='fitted_primary',n=f['source_counts'][j]))
    pd.concat([pd.DataFrame(rows),flow]).to_csv(out/'catalogue_lineage.csv',index=False)
if __name__=='__main__':run()
