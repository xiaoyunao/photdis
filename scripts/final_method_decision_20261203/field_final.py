"""Score the original infrared route and competitors on the registered review identities."""
import sys
import numpy as np
import pandas as pd
import evaluation as ev
from mixed_common import ROOT as MIX, TAB as OLD_TABLES, roster, sha, read, require_compute, digest, atomic_npz, save_json
from paired_evaluation import AD, routed_pdf
from photdis_advisor_statistics import chosen_refs, evaluate, phase_group
from photdis_closeout_common import ess,quantile
from unified_sample_production import histogram_cdf
from pathlib import Path
import json

OUT=MIX.parent/'final_method_decision_20261203'
TAB=OUT/'tables'
C='production_C'
NAMES=[C,'CM','R_prod','Mix-CM10','G','Gaia-CM10','Mix-CM10-Omega','H']
def old_arm(role,p,name):
    path=AD/'predictions'/role/f'{name}.npz'
    assert sha(path)==json.loads(path.with_suffix('.json').read_text())['sha256']
    a=read(path);i=p['original_row']
    np.testing.assert_array_equal(a['ls_id'][i],p['ls_id'])
    assert (a['TYPE'][i]==b'PSF').all()
    ok=a['supported'][i];j=np.searchsorted(a['row'],i[ok])
    np.testing.assert_array_equal(a['row'][j],i[ok])
    return dict(row=np.flatnonzero(ok),supported=ok,**{k:a[k][j] for k in ('mass','mu','mu_edges')})
def routed(p,c,wise):
    request=(p['common_observed_r']<21)&p['q12']
    return routed_pdf({'w1':request},c,wise),request&wise['supported']
def composition(role,p):
    rows=[]
    for attribute,values in dict(channel=p['chosen'],population=phase_group(p),north=p['north'],r_bin=np.digitize(p['common_observed_r'],[16,18,20,20.5,21])).items():
        for value in np.unique(values):
            ok=values==value;w=p['weight'][ok]
            rows.append(dict(attribute=attribute,level=value,n=ok.sum(),weight=w.sum(),ess=ess(w),blocks=len(np.unique(p['sky_block'][ok])),ids=digest(p['ls_id'][ok])))
    pd.DataFrame(rows).to_csv(TAB/f'{role}_composition.csv',index=False)
def run(role):
    require_compute();TAB.mkdir(parents=True,exist_ok=True)
    p=roster(role);assert (p['TYPE']==b'PSF').all()
    z=ev.arms(role,p,[k for k in NAMES if k!='R_prod'])
    wise=old_arm(role,p,'W-C1')
    z['R_prod'],sw=routed(p,z[C],wise)
    z['W-C1']=wise
    refs=chosen_refs(p,json.loads((AD/'roster/roster_receipt.json').read_text())['reference_offsets'])
    composition(role,p)
    h=read(AD/'roster'/f'{role}.npz',['ls_id','chosen','weight','north','sky_block','common_observed_r','class_label','feh'])
    composition('wide_'+role,h)
    cols={k:p[k] for k in ['ls_id','weight','sky_block','north','common_observed_r','chosen','q12']}
    cols['switched']=sw;cols['population']=phase_group(p)
    for ch,v in refs.items():cols[ch+'_ref']=v[:,0]
    for name,a in z.items():
        f=pd.DataFrame(dict(ls_id=p['ls_id'],supported=a['supported']))
        idx=a['row'];f.loc[idx,'mu50']=a['mu'][:,2]
        f.loc[idx,'p_far']=1-histogram_cdf(a['mu_edges'],a['mass'],10+5*np.log10(5.))
        m,_,_=evaluate(p,a,refs,signed=False)
        for ch,arr in m.items():
            f['score_'+ch]=arr[:,0];f['window_'+ch]=arr[:,7]
        f.to_csv(TAB/f'{role}_{name}_plot.csv.gz',index=False)
    pd.DataFrame(cols).to_csv(TAB/f'{role}_plot_roster.csv.gz',index=False)
    pairs=[('CM',C),('R_prod',C),('G',C),('H',C),('W-C1','CM'),('W-C1',C),('R_prod','CM')]
    ev.TAB=TAB;ev.ROOT=OUT
    ev.supports(role,p,z,'final')
    ev.field(role,p,z,'final',pairs)
    print(role,'complete',flush=True)
if __name__=='__main__':run(sys.argv[1])
