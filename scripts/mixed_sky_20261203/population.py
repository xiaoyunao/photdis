"""Count measured stellar proxies, unknown classes and luminosity branches in each source pool."""
from collections import Counter
import pandas as pd
import numpy as np
from mixed_common import *
from unified_sample_training_pool import index
def run():
    require_compute()
    base=read(ROOT/'rosters/training.npz',['ls_id','stratum','label_Mg','common_mag0','sky_block','label_mu'])
    ids=base['ls_id'];order=np.argsort(ids);sorted_ids=ids[order]
    n=len(ids);cls=np.full(n,-1,'i1');feh=np.full(n,np.nan,'f4');seen=np.zeros(n,bool)
    for row in json.loads((S/'training/registry.json').read_text()):
        with np.load(row['path']) as p:
            c=p['class_label'];known=c>=0
            if not known.any():continue
            keys=p['ls_id'][known];ix=index(sorted_ids,keys);ok=ix>=0;i=order[ix[ok]]
            assert not seen[i].any();seen[i]=True
            cls[i]=c[known][ok];feh[i]=p['feh'][known][ok]
    counts=[];hist=[];sky=[]
    gr,rz=(-np.diff(base['common_mag0'],axis=1)).T;g=base['common_mag0'][:,0]
    for layer in range(4):
        s=base['stratum']==layer;ng=s.sum()
        for phase,sel in [('dwarf',cls==0),('giant',cls==1),('intermediate',cls==2),('missing_class',cls<0),('FeH_measured',np.isfinite(feh)),('metal_poor_dwarf',(cls==0)&(feh< -1))]:
            counts.append(dict(stratum=layer,population=phase,n=(s&sel).sum(),denominator=ng))
        for pixel,cnt in zip(*np.unique(base['sky_block'][s],return_counts=True)):sky.append(dict(stratum=layer,block=pixel,n=cnt))
        cuts=[[-np.inf,0,.5,.8,1.4,2,np.inf],[-np.inf,0,.3,.6,1.,np.inf],[-np.inf,16,18,20,21,22,23,np.inf],np.r_[-np.inf,np.arange(-10,21.01,.25),np.inf]]
        h=np.histogramdd(np.c_[gr[s],rz[s],g[s],base['label_Mg'][s]],bins=cuts)[0]
        assert int(h.sum())==ng
        for idx in zip(*np.nonzero(h)):
            vals=dict(stratum=layer,n=int(h[idx]))
            for key,k,edge in zip(['gr','rz','g0','Mg'],idx,cuts):vals[key+'_lo']=edge[k];vals[key+'_hi']=edge[k+1]
            hist.append(vals)
    for name,rows in [('training_population_counts',counts),('training_spatial_counts',sky),('conditional_luminosity_counts',hist)]:
        pd.DataFrame(rows).to_csv(TAB/(name+'.csv.gz'),index=False)
if __name__=='__main__':run()
