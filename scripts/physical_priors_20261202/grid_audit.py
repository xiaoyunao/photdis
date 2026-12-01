"""Measure stage support, luminosity quadrature and licensed grid coverage from extracted nodes."""
from pathlib import Path
import numpy as np
import pandas as pd
from common import *
from inference import model_state,run_rows
from frames import sample
from physics import NAMES
from templates import COMP,SYSTEMS


def inspect():
    start()
    meta=doc(OUT/"protocol.json")
    cal=meta["calibration"]
    lib,per=model_state(cal)
    weight=lib[1]
    sum2=np.sum(weight*weight,axis=0)
    physical=[]
    a=read(ROOT/"templates/population.npz")
    mag=a["mag"][:,0]+cal["offset"][0]; tag=a["tags"]
    for name,w in zip(a["names"],a["weights"].T):
        for grav in range(3):
            for binary in (0,1):
                ok=(tag[:,5]==grav)&(tag[:,6]==binary)
                if not np.any(ok):continue
                wh=w[ok]
                physical.append(dict(component=name,gravity=grav,binary=binary,n=int(ok.sum()),weight=wh.sum(),
                    mass_in_Mg_ge10=wh[mag[ok]>=10].sum(),mass_in_Mg_ge12=wh[mag[ok]>=12].sum()))
    pd.DataFrame(physical).to_csv(OUT/"gravity_binary_carriers.csv",index=False)
    total=0; wd=0; max_eep=0; data=[]
    for path in sorted((ROOT/"templates/DECam").glob("*.npz")):
        q=read(path)["table"]
        total+=len(q); max_eep=max(max_eep,int(q[:,0].max()))
        c=q[:,0]>=1710
        wd+=int(c.sum())
        for phase in np.unique(q[:,5]):
            take=q[q[:,5]==phase]
            data.append(dict(mesh=path.stem,phase=int(phase),count=len(take),min_eep=take[:,0].min(),max_eep=take[:,0].max(),
                             low_Mg=take[:,6].min(),high_Mg=take[:,6].max(),min_logg=take[:,4].min(),max_logg=take[:,4].max()))
    pd.DataFrame(data).to_csv(OUT/"phase_domain.csv.gz",index=False)
    p=sample("development_fields",128)
    np.testing.assert_array_equal(p["ls_id"],meta["pilot128_ids"])
    # Independent extended-limit test of the fixed parameters. Do not recalibrate on this diagnostic.
    a=run_rows(p,cal,(lib,per),meta["mu_step"],meta["mu_limits"],4)
    b=run_rows(p,cal,(lib,per),meta["mu_step"],[-4,29],4)
    check={}
    for j,name in enumerate(NAMES[:4]):
        delta=np.abs(a["mu"][:,j,2]-b["mu"][:,j,2])
        check[name]=dict(absolute_median_changes=np.quantile(delta,[.5,.95,1]),max_shell_shift=np.abs(a["shells"][:,j]-b["shells"][:,j]).max(),
                         max_boundary_mass=a["boundary"][:,j].max())
    save_json(OUT/"quadrature_audit.json",dict(fine_templates=len(weight),effective_prior_templates=1/sum2,quadrature=check,number_eep_rows=total,
              actual_max_eep=max_eep,rows_eep_ge1710=wd,phase_counts_source="phase_domain.csv.gz",ls_ids_bound_to_protocol=True))


if __name__=="__main__":inspect()
