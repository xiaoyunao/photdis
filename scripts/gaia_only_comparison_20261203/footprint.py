"""Estimate W1 routing and support over S using two disjoint probability samples."""
import json
import joblib
import numpy as np
import pandas as pd
from models import CFG,inputs,take
from project_tiles import OUT,PHY,require_compute,atomic_npz
from photdis_closeout_common import read,ess
from photdis.baseline_v1 import support


def run():
    require_compute()
    ad=PHY.parent/'advisor_comparison_20261201/roster/coverage.npz'
    keys=('ls_id','TYPE','north','sky_block','common_observed_r','common_mag0','flux','flux_ivar',
          'wise_flux','wise_flux_ivar','wise_mw_transmission')
    a=read(ad,(*keys,'coverage_weight','q1','wise_snr'))
    a['w1']=a['q1']&(a['wise_snr'][:,0]>20);a['weight']=a['coverage_weight']
    b=read(OUT/'rosters/faint.npz',(*keys,'weight','w1'))
    assert np.all(a['common_observed_r']<21) and np.all(b['common_observed_r']>=21)
    p={k:np.r_[a[k],b[k]] for k in (*keys,'w1','weight')}
    n=len(p['ls_id']);assert len(np.unique(p['ls_id']))==n and (p['TYPE']==b'PSF').all()
    assert (p['weight']>0).all()
    masks={};records=[]
    for name,(pool,schema) in CFG['model_pool_schema'].items():
        model=joblib.load(OUT/'models'/f'{name}.joblib',mmap_mode='r')
        mask=p['w1'] if pool=='w10' else np.ones(n,bool)
        ok=np.zeros(n,bool)
        for ii in np.array_split(np.flatnonzero(mask),max(1,int(mask.sum())//4096)):
            z=take(p,ii);ok[ii]=support(model,inputs(schema,z['common_mag0'],z))
        masks[name]=ok;del model
    use=p['w1']&masks['Gaia-W1CM10']
    masks.update(W1_quality=p['w1'],W1_route_used=use,optical_fallback=~use&masks['Gaia-CM10'],
                 routed_support=use|masks['Gaia-CM10'])
    gr=p['common_mag0'][:,0]-p['common_mag0'][:,1];r=p['common_observed_r'];w=p['weight']
    snr=np.min(p['flux']*np.sqrt(p['flux_ivar']),axis=1)
    groups={'all':np.ones(n,bool)}
    for name,x,edges in [('r',r,[-np.inf,16,18,20,21,22,23]),('gr',gr,[-np.inf,0,.5,.8,1.4,2,np.inf]),
                         ('min_SNR',snr,[0,10,20,50,100,np.inf])]:
        for l,h in zip(edges[:-1],edges[1:]):groups[f'{name}:{l}:{h}']=(x>=l)&(x<h)
    for label,sel in groups.items():
        for side,hemi in [('both',np.ones(n,bool)),('north',p['north']),('south',~p['north'])]:
            good=sel&hemi
            if not good.any():continue
            for arm,flag in masks.items():
                records.append(dict(model=arm,domain=label,hemisphere=side,parent=good.sum(),ess=ess(w[good]),
                    blocks=len(np.unique(p['sky_block'][good])),qualified=(good&flag).sum(),represented_parent=w[good].sum(),
                    represented_qualified=w[good&flag].sum(),fraction=np.average(flag[good],weights=w[good])))
    tmp=OUT/'tables';tmp.mkdir(exist_ok=True)
    pd.DataFrame(records).to_csv(tmp/'footprint_w1_coverage.csv',index=False)
    atomic_npz(OUT/'footprint_support.npz',ls_id=p['ls_id'],TYPE=p['TYPE'],weight=w,**masks)


if __name__=='__main__':run()
