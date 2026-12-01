"""Summarize which luminosities enter the eligible, fitted and reweighted references."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]/"manifests/physical_priors_20261202"


def run():
    table=pd.read_csv(ROOT/"reference_lf.csv.gz")
    out=[]
    # Count cells absent after compression and compare complete conditional luminosity distributions.
    for key,part in table.groupby(["gr","rz","r"],sort=True):
        counts=part.groupby("Mg")[["eligible","fit","ipw"]].sum()
        n=counts.sum()
        rec=dict(gr=key[0],rz=key[1],r=key[2],eligible_n=n.eligible,fit_n=n.fit,ipw_total=n.ipw,
                 occupied_eligible_cells=len(counts),occupied_fit_cells=int((counts.fit>0).sum()),
                 no_fitted_counterpart_n=counts.loc[counts.fit==0,"eligible"].sum())
        for col in ("eligible","fit","ipw"):
            total=n[col]
            for name,mask in (("Mg_lt3",part.Mg<=52),("Mg_ge10",part.Mg>=81),
                              ("Gaia",part.source==0),("SpecDis",part.source==1),("SPDist",part.source==2)):
                rec[col+"_"+name]=part.loc[mask,col].sum()/total if total else np.nan
            if col!="eligible":
                rec[col+"_TV_to_eligible"]=(abs(counts[col]/total-counts.eligible/n.eligible).sum()/2 if total else np.nan)
        out.append(rec)
    pd.DataFrame(out).to_csv(ROOT/"reference_domains.csv",index=False)


if __name__=="__main__":run()
