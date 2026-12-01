"""Reconstruct original sky weights and independent HSC selection before physical evaluation."""
import csv
import healpy as hp
import numpy as np
from common import *
from photdis.stage1 import hash_ids,galactic
from photdis_advisor_models import receipt_read
from photdis_publication_hsc import load_field
from photdis_closeout_deep import SURVEY_FIELDS, projected_morphology, hsc_dust_coefficients, archived, BC
from unified_sample_population import phase_group

OBS=("ls_id","TYPE","source_id","RA","DEC","l","b","north","flux","flux_ivar","mw_transmission","common_observed_r","common_mag0","sky_block")
ROLES=("development_fields","fixed_review_fields","development_clusters","fixed_review_clusters","faint","ELAIS-N1","E-COSMOS")
SEED=20261202


def ranked(p,labels,n,priority=None):
    """Fixed-size stratified sample; equal minimum per cell then proportional allocation."""
    labels=np.array(labels)
    _,group,counts=np.unique(labels,axis=0,return_inverse=True,return_counts=True)
    total=min(n,len(group))
    if total<len(counts): raise ValueError("Requested sample cannot represent every cell")
    priority=np.ones(len(counts)) if priority is None else np.bincount(group,priority)/counts
    cap=np.minimum(counts,max(1,min(32,total//(2*len(counts)))))
    wish=counts-cap
    while cap.sum()<total:
        free=total-cap.sum(); prop=wish*priority
        take=np.minimum(wish,np.floor(prop/prop.sum()*free).astype(int))
        if take.sum()==0:
            take[np.argsort(-prop,kind="stable")[:free]]=1
        cap+=take; wish-=take
    h=hash_ids(p["ls_id"]+SEED)
    idx=np.lexsort((p["ls_id"],h,group))
    rank=np.empty(len(group),int)
    rank[idx]=np.arange(len(group))-np.r_[0,np.cumsum(counts)[:-1]][group[idx]]
    return np.flatnonzero(rank<cap[group]),cap[group]/counts[group]


def faint_frame():
    marker=FROZEN/"sample/complete.json"; sm=doc(marker)
    source=doc(verified_input(marker.with_name("partitions.json"),marker,sm["partitions_sha256"]))
    pmap={Path(row["path"]).parent.name:row for row in source}
    selected=RESULT/"coverage/probability_sample.csv"
    receipt=doc(RESULT/"coverage/complete.json")
    rows=list(csv.DictReader(verified_input(selected,RESULT,receipt["outputs"][selected.name]).open()))
    parts=[]
    for row in rows:
        entry=pmap[row["partition"]]
        p=read(verified_input(Path(entry["path"]),marker,entry["sha256"]),OBS)
        n=int(row["n"])
        index=np.argpartition(hash_ids(p["ls_id"]+20261129),n-1)[:n]
        keep=index[p["common_observed_r"][index]>=21]
        s=subgroup(p,keep)
        s.update(original_probability=np.full(len(keep),1/float(row["weight"])),partition=np.full(len(keep),row["partition"]))
        parts.append(s)
    return {k:np.concatenate([p[k] for p in parts]) for k in parts[0]}


def deep_frame(field):
    receipt=doc(RESULT/"deep/complete.json")
    p,ext,_=load_field(field,receipt)
    rows,morph,old,source=projected_morphology(field,p)
    assert source==receipt["inputs"][field]["morphology"]
    keys=("field","r_low","r_high","matched","i_compact","i_extended","i_unknown")
    archived_rows=list(csv.DictReader((RESULT/"deep/morphology_domains.csv").open()))
    for row in rows:
        other=next(r for r in archived_rows if r["field"]==field and float(r["r_low"])==row["r_low"])
        assert all(row[k]==int(other[k]) for k in keys[3:])
    r=p["common_observed_r"]
    block=hp.ang2pix(128,p["RA"],p["DEC"],nest=True,lonlat=True)
    anchor=hash_ids(block+20261127)%3==0
    assert np.isin(ext["ls_id"][ext["anchor"]],p["ls_id"][anchor]).all()
    flux=p["deep_flux_microjy"][:,[2,4]].astype(float); error=p["deep_error_microjy"][:,[2,4]].astype(float)
    dust=hsc_dust_coefficients(archived(BC))[[2,4]]
    unit=10**(.4*p["EBV"][:,None]*dust)/3.631
    q=p["deep_quality"][:,[2,4]]&np.isfinite(flux+error)&(error>0)
    f=p["deep_flux_microjy"][:,[0,1,3]]; e=p["deep_error_microjy"][:,[0,1,3]]
    with np.errstate(invalid="ignore",divide="ignore"):
        good=p["deep_quality"][:,[0,1,3]].all(1)&(f>0).all(1)&((2.5/np.log(10))*e/f<.04).all(1)
        good&=((2.5/np.log(10))/(p["flux"]*np.sqrt(p["flux_ivar"]))<.037).all(1)
    bright=anchor & good & p["outside_bright_star_mask"].astype(bool)&p["in_geometric_proxy"]&p["hsc_star"].astype(bool)&(r>=16)&(r<20)
    main=(morph==1)&~anchor&(r>=20)&(r<23)
    p["l"],p["b"]=galactic(p["RA"],p["DEC"])
    output={k:p[k] for k in OBS}
    output.update(held_flux=flux*unit,held_err=error*unit,held_valid=q,old_hsc_star=p["hsc_star"],i_morph=morph,
                  bright=bright,main=main,anchor=anchor,deep_id=p["deep_id"],original_probability=np.ones(len(r)))
    counts=[]
    for lo in (16,18,20,21,22):
        hi=18 if lo==16 else 20 if lo==18 else lo+1
        use=(r>=lo)&(r<hi)
        counts.append(dict(field=field,low=lo,high=hi,matched=int(use.sum()),i_compact=int((use&(morph==1)).sum()),
                 i_extended=int((use&(morph==2)).sum()),i_unknown=int((use&(morph==0)).sum()),
                 calibration_parent=int((use&bright).sum()),evaluation_parent=int((use&main).sum()),
                 i_valid=int((use&main&q[:,0]).sum()),y_valid=int((use&main&q[:,1]).sum())))
    return output,counts


def prepare():
    start(); folder=ROOT/"frames"; folder.mkdir(exist_ok=True); counts=[]
    for role in (*SURVEY_FIELDS,"faint"):
        if role=="faint":
            p=faint_frame()
        else:
            p,c=deep_frame(role); counts+=c
        assert (p["TYPE"]==b"PSF").all() and len(np.unique(p["ls_id"]))==len(p["ls_id"])
        atomic_npz(folder/f"{role}.npz",**p)
    csv_rows(OUT/"hsc_parent.csv",counts)


def sample(role,n,bright=False):
    if role in ROLES[:4]:
        p,_=receipt_read(ADVISOR,role)
        p["original_probability"]=1/p.get("weight",np.ones(len(p["ls_id"])))
    else: p=read(ROOT/"frames"/f"{role}.npz")
    p["original_row"]=np.arange(len(p["ls_id"]))
    groups=[]; priority=None
    r=p["common_observed_r"]
    if role in SURVEY_FIELDS:
        p=subgroup(p,np.flatnonzero(p["bright" if bright else "main"]))
        r=p["common_observed_r"]
    if "clusters" in role:
        groups=[p["system"],np.digitize(r,[16,18,20,20.5])]
    elif "fields" in role:
        pop=phase_group(p)
        groups=[p["chosen"],p["north"],pop,np.digitize(r,[18,20])]
        priority=1+4*(r>=20)+4*(pop==3)+2*(pop==1)
    else:
        groups=[p["north"],np.digitize(r,[20,21,22]),bin_id(p["common_mag0"][:,0]-p["common_mag0"][:,1],GR)]
    grouped=np.column_stack(groups)
    prob=np.ones(len(r)); selected=[]
    outer=p["system"] if "clusters" in role else np.digitize(r,[21,22]) if role in SURVEY_FIELDS and not bright else np.zeros(len(r))
    for val in np.unique(outer):
        rows=np.where(outer==val)[0]
        ix,pr=ranked({"ls_id":p["ls_id"][rows]},grouped[rows],n,None if priority is None else priority[rows])
        prob[rows]=pr; selected.extend(rows[ix])
    selected=np.sort(selected); p["new_probability"]=prob
    p["weight"]=1/(prob*p["original_probability"])
    return subgroup(p,selected)


if __name__=="__main__": prepare()
