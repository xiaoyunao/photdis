"""Export keyed sensitivity, flags and independently inspectable branch decompositions."""
import numpy as np
import pandas as pd
from common import *
from photdis_closeout_common import quantile
from physics import NAMES


def calibration_table():
    a=read(ROOT/"optical_anchors.npz")
    info=doc(OUT/"protocol.json")["calibration"]
    assert sha(ROOT/"optical_anchors.npz")==info["anchor_sha256"]
    rows=[]
    for key,x,edges in (("g-r",a["colour"][:,0],GR),("Fe/H",a["feh"],[-np.inf,-1.5,-1.,-.5,0,np.inf]),
                        ("class",a["class_label"],[-np.inf,-.5,.5,1.5,2.5,3.5,np.inf])):
        for lo,hi in zip(edges[:-1],edges[1:]):
            use=(x>=lo)&(x<hi)
            if not use.any():continue
            for b,band in enumerate("grz"):
                res=a["residual"][use,b]-info["offset"][b]
                q=np.quantile(res,[.16,.5,.84])
                rows.append(dict(domain=key,low=lo,high=hi,band=band,n=len(res),q16=q[0],q50=q[1],q84=q[2]))
    pd.DataFrame(rows).to_csv(OUT/"development_residuals.csv",index=False)


def describe(p,z,role):
    dirpath=ROOT/"source_diagnostics"; dirpath.mkdir(exist_ok=True)
    wd=pd.read_csv(Path(__file__).with_name("white_dwarf_crossmatch.csv"))
    ids=p["ls_id"]; gr=p["common_mag0"][:,0]-p["common_mag0"][:,1]
    rz=p["common_mag0"][:,1]-p["common_mag0"][:,2]
    diff=z["mu"][:,1,2]-z["mu"][:,0,2]
    shells=z["shells"][:,1]-z["shells"][:,0]
    dst=dirpath/f"{role}.npz"
    stored={k:z[k] for k in ("ls_id","TYPE","mu","branch","shells","prior_branch","log_branch_evidence","min_chi2","misfit","boundary")}
    stored.update({k:p[k] for k in ("north","sky_block","l","b","common_observed_r","original_probability","new_probability","weight")})
    if "i_morph" in p:stored["i_morph"]=p["i_morph"]
    stored.update(gr=gr,rz=rz,delta_mu50=diff,delta_shells=shells,sensitive=(abs(diff)>=.5)|(abs(shells[:,2:].sum(1))>=.2),
                  rare_gaia=np.isin(ids,wd.ls_id),historical47=np.isin(ids,wd.ls_id[wd.historical47]),
                  wd_match=np.isin(ids,wd.ls_id[wd.in_published_catalogue]),models=np.array(NAMES[:z["mu"].shape[1]]))
    atomic_npz(dst,**stored)
    record=dict(role=role,n=len(ids),sha256=sha(dst),path=str(dst),
                supported=len(ids),bad_fit=int(z["misfit"].sum()),rare_gaia=int(stored["rare_gaia"].sum()),
                historical47=int(stored["historical47"].sum()),wd_match=int(stored["wd_match"].sum()),
                probability_range=[p["new_probability"].min(),p["new_probability"].max()])
    if role=="faint":
        columns={k:stored[k] for k in ("ls_id","gr","rz","common_observed_r","sky_block","north","weight","original_probability","new_probability","min_chi2","misfit","delta_mu50","sensitive")}
        for j,name in enumerate(("lt2","2_5","5_10","ge10")):
            columns["delta_P_"+name]=shells[:,j]
        for m,name in enumerate(("G","H")):
            for j,q in enumerate(("025","16","50","84","975")):columns[name+"_mu"+q]=z["mu"][:,m,j]
            for j,b in enumerate(("dwarf","giant","intermediate")):columns[name+"_P_"+b]=z["branch"][:,m,j]
        pd.DataFrame(columns).to_csv(OUT/"faint_sources.csv.gz",index=False)
    examples=[]
    for gi,ri in BOXES:
        eligible=(bin_id(gr,GR)==gi)&(bin_id(rz,RZ)==ri)
        if not eligible.any():continue
        sub=np.flatnonzero(eligible)
        # Two real examples around weighted quartiles; never select by a reference distance.
        cut=quantile(p["common_observed_r"][sub],p["weight"][sub],[.25,.75])
        for r in cut:
            i=sub[np.argmin(abs(p["common_observed_r"][sub]-r))]
            for j,name in enumerate(NAMES[:z["mu"].shape[1]]):
                pi=z["prior_branch"][i,j]; evidence=z["log_branch_evidence"][i,j]
                post=z["branch"][i,j]
                examples.append(dict(role=role,model=name,ls_id=ids[i],r=p["common_observed_r"][i],gr=gr[i],rz=rz[i],gr_bin=gi,rz_bin=ri,
                  prior_dwarf=pi[0],prior_giant=pi[1],log_meanL_dwarf=evidence[0]-np.log(pi[0]),log_meanL_giant=evidence[1]-np.log(pi[1]),
                  posterior_dwarf=post[0],posterior_giant=post[1],mu50=z["mu"][i,j,2],min_chi2=z["min_chi2"][i]))
    return record,examples
