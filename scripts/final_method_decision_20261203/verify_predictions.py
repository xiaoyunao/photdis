"""Check the frozen predictions against cached members and validate the exact route."""
import json
import numpy as np
import pandas as pd
from mixed_common import sha,read,digest,save_json,require_compute,roster
from paired_evaluation import physical,load
from physics import NAMES as PHYSICAL
from cluster_final import DIR,ROLE,EMP,PHY,ids_to,ready,ev
from field_final import OUT,TAB,C
def run():
    require_compute();p=read(DIR/'roster.npz');cap=roster(ROLE)
    ix=ids_to(p['ls_id'],cap['ls_id']);baseline=ev.arms(ROLE,cap,[C,'CM',*EMP])
    phys,q=physical(ROLE);np.testing.assert_array_equal(phys['ls_id'],cap['ls_id'])
    for name in PHY:baseline[name]=load(ROLE,cap,name,q)
    from field_final import old_arm,routed
    wise=old_arm(ROLE,cap,'W-C1');baseline['R_prod']=routed(cap,baseline[C],wise)[0]
    pd.DataFrame(dict(ls_id=cap['ls_id'],weight=cap['weight'],old_row=cap['original_row'])).to_csv(TAB/'cluster_cap_weights.csv.gz',index=False)
    summary=[]
    for name,z in baseline.items():
        assert ready(name)
        a=read(DIR/(name+'.npz'));s=a['supported'];i=a['row']
        np.testing.assert_array_equal(np.flatnonzero(s),i)
        np.testing.assert_array_equal(s[ix],z['supported'])
        j=np.searchsorted(i,ix[z['row']]);np.testing.assert_array_equal(i[j],ix[z['row']])
        np.testing.assert_allclose(a['mu'][j],z['mu'],rtol=1e-7,atol=2e-6)
        # Native routed histograms can be zero-padded to a second arm's grid.
        other=z['mass'];mass=a['mass'][j]
        size=min(mass.shape[1],other.shape[1]);np.testing.assert_allclose(mass[:,:size],other[:,:size],rtol=2e-7,atol=2e-7)
        assert max(np.sum(mass[:,size:]),np.sum(other[:,size:]))<1e-6
        np.testing.assert_allclose(a['mu_edges'][j,:size+1],z['mu_edges'][:,:size+1],atol=2e-6)
        assert np.isfinite(a['mu']).all() and (np.diff(a['mu'])>=0).all() and (np.diff(a['mu_edges'])>0).all() and (a['mass']>=0).all()
        norm=np.max(np.abs(a['mass'].sum(1,dtype=float)-1));assert norm<2e-6
        summary.append(dict(model=name,n=len(s),supported=len(i),cached_verified=len(j),max_normalization_error=norm,
             max_cached_quantile_error=np.max(abs(a['mu'][j]-z['mu'])),row_hash=digest(p['ls_id'][i]),archive=sha(DIR/(name+'.npz'))))
    a,b,w=[read(DIR/(n+'.npz')) for n in [C,'R_prod','W-C1']]
    switch=(p['common_observed_r']<21)&p['q12']&w['supported']
    np.testing.assert_array_equal(switch,read(DIR/'switch.npz')['switched'])
    np.testing.assert_array_equal(b['supported'],switch|a['supported'])
    for mask,arm in [(switch,w),(~switch&a['supported'],a)]:
        idx=np.flatnonzero(mask);j=np.searchsorted(b['row'],idx);k=np.searchsorted(arm['row'],idx)
        np.testing.assert_array_equal(b['mu'][j],arm['mu'][k])
        np.testing.assert_allclose(b['mass'][j,:arm['mass'].shape[1]],arm['mass'][k],atol=2e-7)
    save_json(TAB/'prediction_validation.json',dict(roster=sha(DIR/'roster.npz'),members=len(switch),cap=len(ix),switched=int(switch.sum()),physical_missing=len(switch)-len(ix),empirical_missing=int((p['common_observed_r']<21).sum()-len(ix)),products=summary))
if __name__=='__main__':run()
