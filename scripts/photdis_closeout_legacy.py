"""Reproduce the original weak-Gaia dwarf benchmark and its exact S intersection."""

import json

import numpy as np

from photdis.stage1 import require_compute
from unified_sample_training_pool import index
from photdis_closeout_common import FROZEN, RESULT, csv_rows, finish, read, sha, verified_input
from photdis_closeout_references import moments, METRICS
from photdis_closeout_systems import nearby_partitions

DEST=RESULT/"legacy"


def run():
    DEST.mkdir(parents=True,exist_ok=True)
    root=FROZEN.parent/"final_catalogue/benchmark"
    roster=root/"parent.npz"
    marker=root/"parent.json"
    receipts=json.loads(marker.read_text())
    t=read(verified_input(roster,marker,receipts["outputs"][roster.name]))
    archive=root/"archives/bailer_jones"
    bm=archive/"complete.json"
    q=archive/"matched.npz"
    receipt=json.loads(bm.read_text())
    b=read(verified_input(q,bm,receipt["outputs"][q.name]))
    order=np.argsort(b["source_id"])
    p=index(b["source_id"][order],t["source_id"])
    central=t["qrf_quantiles_kpc"][:,2]
    good=t["unique_gaia"]&(p>=0)&(t["state"]>=2)&np.isfinite(central)&(central>0)
    good &= (t["class_label"]==0)&np.isin(t["gaia_state"],(3,4,5))&(t["TYPE"].astype("U")=="PSF")
    bj=np.full((len(p),3), np.nan)
    bj[good]=b["BJ_photogeometric"][order[p[good]]]
    good &= np.isfinite(bj[:,1])&(bj[:,1]>0)
    domains={f"{ref}_{side}":good&((t["region"]==side) if side!="all" else True)&(t[f"{ref}_kpc"]>=2)&(t[f"{ref}_kpc"]<5)
             for ref in ("specdis","spdist") for side in ("all","north","south_low")}
    assert domains["specdis_all"].sum()==9355 and domains["spdist_all"].sum()==8927
    eu=np.logical_or.reduce(list(domains.values()))
    oldid=t["ls_id"][eu]
    newmu=np.full((len(p),5),np.nan)
    newr=np.full(len(p),np.nan)
    inside=np.zeros(len(p),bool)
    old_order=np.argsort(t["ls_id"])
    annex=[]
    for file, bound in nearby_partitions(t["RA"][eu],t["DEC"][eu]):
        a=read(file,("ls_id","TYPE","common_observed_r"))
        local=np.flatnonzero(np.isin(a["ls_id"],oldid))
        if not len(local):
            continue
        name=file.parent.name
        s=FROZEN/"production/production"/name
        record=s/"complete.json"
        qread=s/"states.npz"
        meta=json.loads(record.read_text())
        p0=read(verified_input(qread,record,meta["outputs"][qread.name]),("ls_id","TYPE","state","mu_quantiles"))
        np.testing.assert_array_equal(p0["ls_id"][local],a["ls_id"][local])
        target=old_order[index(t["ls_id"][old_order],a["ls_id"][local])]
        assert (p0["TYPE"][local]==b"PSF").all() and not inside[target].any()
        inside[target]=True
        newr[target]=a["common_observed_r"][local]
        newmu[target]=p0["mu_quantiles"][local]
        annex.append((name,sha(record)))
    vr=FROZEN/"validation/final_roster.npz"
    vm=vr.with_name("complete.json")
    vd=read(verified_input(vr,vm,json.loads(vm.read_text())["roster"]),("ls_id",))
    exact_final=np.isin(t["ls_id"],vd["ls_id"])
    rr=np.isfinite(newmu[:,2])
    with np.errstate(divide="ignore",invalid="ignore"):
        prev=10+5*np.log10(t["qrf_quantiles_kpc"])
        photo=np.full_like(prev,np.nan)
        photo[:,1:4]=10+5*np.log10(bj)
    out=[]
    for label,group in domains.items():
        ref,region=label.split("_",1)
        mu=10+5*np.log10(t[f"{ref}_kpc"][group])
        for cohort,j in (("exact_historical_sample",np.ones(group.sum(),bool)),("old_members_in_S",inside[group]),
                         ("S_18_20_new_pdf_common",rr[group]&(newr[group]>=18)&(newr[group]<20)),
                         ("S_18_20_in_final_heldout_match",rr[group]&(newr[group]>=18)&(newr[group]<20)&exact_final[group])):
            for method,x in (("old_native_QRF",prev),("frozen_common_QRF",newmu),("BJ_photogeometric",photo)):
                use=j&np.isfinite(x[group,2])
                out.append(dict(reference=ref,region=region,cohort=cohort,method=method,roster_n=int(group.sum()),
                     selected_n=int(j.sum()),n=int(use.sum()),**dict(zip(METRICS,moments(x[group][use],mu[use],np.ones(use.sum()))))))
    csv_rows(DEST/"historical_benchmark_intersection.csv",out)
    csv_rows(DEST/"production_evidence.csv",[dict(partition=name,receipt=digest) for name,digest in annex])
    finish("legacy",dict(historical_roster=sha(marker),historical_BJ=sha(bm),new_final_roster=sha(vm)),
           ["Historical bright weak-geometry dwarf benchmark framed by the original sky role, rows and spectral distances.",
            "Exact native-identity intersection with the frozen S, production results and new independent validation is reported.",
            "Historical intersection results describe the historical cohort. New independent performance is in references."])


if __name__=="__main__":
    require_compute()
    run()
