"""Inspect joint luminosity/gravity coverage rather than interpreting an EEP number as a population."""
import numpy as np
import pandas as pd
from common import *


def run():
    start()
    rows=[]
    for path in sorted((ROOT/"templates/DECam").glob("*.npz")):
        q=read(path)["table"]
        groups={"entire_grid":np.ones(len(q),bool),"EEP_1710_plus":q[:,0]>=1710,"logg_ge7":q[:,4]>=7,
                "logg_ge7_Mg_ge10":(q[:,4]>=7)&(q[:,6]>=10),"logg_ge7_Mg_ge12":(q[:,4]>=7)&(q[:,6]>=12)}
        for key,ok in groups.items():
            t=q[ok]
            rows.append(dict(mesh=path.stem,domain=key,rows=len(t),ages=len(np.unique(t[:,1])),
                             Mg_min=t[:,6].min() if len(t) else None,Mg_max=t[:,6].max() if len(t) else None,
                             gr_min=(t[:,6]-t[:,7]).min() if len(t) else None,gr_max=(t[:,6]-t[:,7]).max() if len(t) else None))
    pd.DataFrame(rows).to_csv(OUT/"cooling_support.csv.gz",index=False)
    stage=[]
    for role in ("development_fields","fixed_review_fields","development_clusters","fixed_review_clusters","faint","ELAIS-N1","E-COSMOS"):
        q=read(ROOT/"rosters"/(role+".npz"));r=q["common_observed_r"]
        names=q["system"] if "system" in q else np.full(len(r),role)
        for name in np.unique(names):
            for lo,hi in ((-np.inf,16),(16,18),(18,20),(20,21),(21,22),(22,23)):
                ok=(names==name)&(r>=lo)&(r<hi)
                if not np.any(ok):continue
                stage.append(dict(role=role,system=name,r_low=lo,r_high=hi,sampled=ok.sum(),expected_frame=sum(1/q["new_probability"][ok]),
                                  expanded_parent=q["weight"][ok].sum(),sky_blocks=len(np.unique(q["sky_block"][ok]))))
    pd.DataFrame(stage).to_csv(OUT/"roster_denominators.csv",index=False)


if __name__=="__main__":run()
