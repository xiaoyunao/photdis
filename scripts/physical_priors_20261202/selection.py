"""Census the retained training frame and conditional Gaia response in registry shards."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr, roots_hermitenorm
from common import *
from unified_sample_training_pool import selected_labels, CHANNELS
from unified_sample_population import phase_group

KEYS = ("ls_id","TYPE","reference_role","common_observed_r","common_mag0","class_label","feh",
        "gaia_geometry_quality","gaia_signed_quality","gaia_parallax_error","gaia_parallax_corrected",
        "specdis_qualified","spdist_qualified",*(f"{k}_{s}" for k in CHANNELS for s in ("mu","sigma_mu")))
FIELDS = ["source","gr","rz","r","distance","population","Mg"]


def shard(entry, offsets, fit):
    p=read(verified_input(Path(entry["path"]),"registry",entry["sha256"]),KEYS)
    assert (p["TYPE"]==b"PSF").all()
    chosen,mu,err=selected_labels(p,offsets)
    g,r,z=p["common_mag0"].T
    colour=bin_id(g-r,GR)
    rb=bin_id(p["common_observed_r"],R)
    use=(p["reference_role"]==1)&(chosen>=0)
    t=np.column_stack((chosen,colour,bin_id(r-z,RZ),rb,bin_id(10**((mu-10)/5),D),
                       phase_group(p),bin_id(g-mu,MG)))[use].astype("i2")
    formal=p["gaia_parallax_error"].astype(float)
    signed=p["gaia_signed_quality"]
    geometry=p["gaia_geometry_quality"]
    obs=np.isfinite(formal)&(formal>0)&np.isfinite(p["gaia_parallax_corrected"])
    envelope=np.full(len(formal),np.nan)
    envelope[obs]=1/(20*np.hypot(formal[obs],.015))
    node,weight=roots_hermitenorm(12)
    weight/=weight.sum()
    responses=[]
    for ch in CHANNELS[1:]:
        sub=obs & p[ch+"_qualified"]
        m=(p[ch+"_mu"][sub]+offsets[ch]).astype(float)
        sig=p[ch+"_sigma_mu"][sub]
        f=formal[sub]
        # The floor enters the published cut. Only formal noise is independent.
        true=10**((10-m[:,None]-sig[:,None]*node)/5)
        cut=20*np.hypot(f,.015)
        a=pd.DataFrame(dict(channel=ch,gr=colour[sub],r=rb[sub],distance=bin_id(10**((m-10)/5),D),
               error_bin=np.digitize(f,[.015,.025,.05,.1,.2]),n=1,signed=signed[sub].astype(int),
               geom=geometry[sub].astype(int),chosen_gaia=(chosen[sub]==0).astype(int),
               chosen_channel=(chosen[sub]==CHANNELS.index(ch)).astype(int),actual_fit=np.isin(p["ls_id"][sub],fit).astype(int),
               actual_gaia_fit=(np.isin(p["ls_id"][sub],fit)&(chosen[sub]==0)).astype(int)))
        for shift,key in ((0.,"accept"),(-.015,"accept_shared_minus"),(.015,"accept_shared_plus")):
            a[key]=ndtr((true+shift-cut[:,None])/f[:,None])@weight
        responses.append(a.groupby(["channel","gr","r","distance","error_bin"],as_index=False).sum())
    return t,pd.concat(responses),np.column_stack((formal[geometry],envelope[geometry],p["gaia_mu"][geometry])).astype("f4")


def main():
    start()
    folder=FROZEN/"training"
    receipt=doc(folder/"complete.json")
    fit=read(verified_input(folder/"representative.npz",folder,receipt["training"]["representative"]["sha256"]))
    registry=doc(verified_input(folder/"registry.json",folder,receipt["registration_sha256"]))
    offsets=doc(folder/"scales.json")["offset_mu"]
    pool=[]; responses=[]; env=[]
    with ProcessPoolExecutor(4, mp_context=get_context("fork")) as executor:
        # Keep the fit identities resident per worker, rather than sending them per shard.
        global FIT, OFF
        FIT=fit["ls_id"]; OFF=offsets
        for t,a,e in executor.map(work,registry,chunksize=4):
            pool.append(t); responses.append(a); env.append(e)
    frame=pd.DataFrame(np.concatenate(pool),columns=FIELDS)
    assert len(frame)==receipt["full_training_eligible"]
    g,r,z=fit["common_mag0"].T
    sel=pd.DataFrame(dict(source=fit["label_source"],gr=bin_id(g-r,GR),rz=bin_id(r-z,RZ),r=bin_id(fit["common_observed_r"],R),
                          distance=bin_id(10**((fit["label_mu"]-10)/5),D),population=phase_group(fit),Mg=bin_id(g-fit["label_mu"],MG),
                          fit=1,ipw=fit["reference_weight"]))
    lf=frame.groupby(FIELDS).size().rename("eligible").to_frame().join(sel.groupby(FIELDS)[["fit","ipw"]].sum()).fillna(0).reset_index()
    assert np.isclose(lf.ipw.sum(),lf.eligible.sum())
    lf.to_csv(OUT/"reference_lf.csv.gz",index=False)
    key=["channel","gr","r","distance","error_bin"]
    response=pd.concat(responses).groupby(key).sum().reset_index()
    response.to_csv(OUT/"gaia_response.csv.gz",index=False)
    e=np.concatenate(env); levels=[0,.05,.16,.5,.84,.95,1]
    save_json(OUT/"selection.json",dict(training_pool=len(frame),fitted=len(sel),ipw=lf.ipw.sum(),
      geometric_entries=len(e),quantiles=levels,formal_mas=np.quantile(e[:,0],levels),envelope_kpc=np.quantile(e[:,1],levels),
      actual_label_kpc=np.quantile(10**((e[:,2]-10)/5),levels),normal_quadrature=12,by_channel=lf.groupby("source")[["eligible","fit","ipw"]].sum().to_dict(),
      source_sha256=sha(folder/"complete.json"),all_registry_partitions=len(registry)))
    print(doc(OUT/"selection.json"),flush=True)


def work(entry):
    return shard(entry,OFF,FIT)


if __name__=="__main__":
    main()
