"""Identify the absolute-luminosity solutions on the paired cluster transfer sample."""
import numpy as np
import pandas as pd
from paired_evaluation import load, TAB
from project_tiles import OUT,require_compute
from photdis_closeout_common import read,quantile,ess
from unified_sample_production import histogram_cdf


def run():
    require_compute()
    role='fixed_review_clusters'
    p=read(OUT/'rosters'/f'{role}.npz')
    models={n:load(role,p,n) for n in ('Gaia-C10','Gaia-CM10','CM')}
    gate=read(OUT/'pairs'/f'{role}.npz')['Gaia-CM10__Gaia-C10']
    results=[]
    for system in np.unique(p['system']):
        for low,high in [(18,20),(20,21)]:
            r=p['common_observed_r']
            rows=gate[(p['system'][gate]==system)&(r[gate]>=low)&(r[gate]<high)]
            rows=rows[models['CM']['supported'][rows]]
            if not len(rows):continue
            w=p['weight'][rows]
            g=p['common_mag0'][rows,0]
            for name,z in models.items():
                i=np.searchsorted(z['row'],rows)
                np.testing.assert_array_equal(z['row'][i],rows)
                mass=z['mass'][i];edges=z['mu_edges'][i]
                results.append(dict(system=system,model=name,low=low,high=high,n=len(i),ess=ess(w),
                    cluster_Mg=quantile(g-p['mu'][rows],w,[.5])[0],
                    model_Mg=quantile(g-z['mu'][i,2],w,[.5])[0],
                    mean_P_Mg_ge10=np.average(histogram_cdf(edges,mass,g-10),weights=w),
                    mean_P_d_lt1kpc=np.average(histogram_cdf(edges,mass,10.),weights=w)))
    pd.DataFrame(results).to_csv(TAB/'cluster_luminosity.csv',index=False)


if __name__=='__main__':run()
