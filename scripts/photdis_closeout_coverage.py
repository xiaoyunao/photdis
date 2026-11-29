"""One registered probability sample of the audited state files for the information-domain figure."""

import hashlib
import json
from pathlib import Path

import numpy as np

from photdis.stage1 import hash_ids, require_compute
from photdis_closeout_common import FROZEN, RESULT, atomic_npz, csv_rows, finish, read, sha, verified_input

DEST=RESULT/"coverage"
R_EDGES=np.linspace(13,23,51)
COLOR_EDGES=np.linspace(-.5,2.75,66)
ABS_EDGES=np.linspace(-7,19,79)


def bin2(x,y,edges,weights=None):
    return np.histogram2d(x,y,bins=edges,weights=weights)[0]


def run():
    DEST.mkdir(parents=True,exist_ok=True)
    a=FROZEN/"sample/partitions.json"
    sample=a.with_name("complete.json")
    meta=json.loads(sample.read_text())
    files=json.loads(verified_input(a,sample,meta["partitions_sha256"]).read_text())
    rng_seed=b"photdis_closeout_20261129_coverage"
    histories={k:np.zeros((len(R_EDGES)-1,len(COLOR_EDGES)-1)) for k in ("S_weight","S_n","support_weight","support_n","weight2")}
    audit=[]
    for side in ("north","south"):
        belonging=[b for b in files if Path(b["path"]).parent.name.startswith(side+"_") and b["counts"]["sample"]]
        choose=sorted(belonging,key=lambda b:hashlib.sha256(rng_seed+Path(b["path"]).parent.name.encode()).digest())
        draw=choose[:int(np.ceil(len(choose)/12))]
        p1=len(draw)/len(belonging)
        for desc in draw:
            p=Path(desc["path"])
            marker=FROZEN/"production/production"/p.parent.name/"complete.json"
            state=marker.with_name("states.npz")
            info=json.loads(marker.read_text())
            a=read(p,("ls_id","TYPE","common_observed_r","common_mag0"))
            z=read(state,("ls_id","TYPE","state"))
            np.testing.assert_array_equal(a["ls_id"],z["ls_id"])
            assert (a["TYPE"]==b"PSF").all() and (z["TYPE"]==b"PSF").all()
            total=len(a["ls_id"])
            assert total==info["sources"]==desc["counts"]["sample"]
            n=min(4096,total)
            h=hash_ids(a["ls_id"]+20261129)
            j=np.argpartition(h,n-1)[:n]
            support=z["state"][j]>0
            w=1/(p1*n/total)
            r=a["common_observed_r"][j]
            c=a["common_mag0"][j,0]-a["common_mag0"][j,1]
            target=(R_EDGES,COLOR_EDGES)
            histories["S_n"]+=bin2(r,c,target)
            histories["support_n"]+=bin2(r[support],c[support],target)
            histories["S_weight"]+=w*bin2(r,c,target)
            histories["support_weight"]+=w*bin2(r[support],c[support],target)
            histories["weight2"]+=w*w*bin2(r,c,target)
            audit.append(dict(partition=p.parent.name,side=side,n=n,with_pdf=int(support.sum()),whole_rows=total,
                 stage1_inclusion=p1,stage2_inclusion=n/total,weight=w,
                 plot_in_range=int(((r>=R_EDGES[0])&(r<23)&(c>=COLOR_EDGES[0])&(c<COLOR_EDGES[-1])).sum()),
                 production_receipt=sha(marker)))
    marker=FROZEN/"model/freeze.json"
    model=json.loads(marker.read_text())
    b=FROZEN/"training"/f'{model["selected"]}.npz'
    train=read(b,("TYPE","common_mag0","label_mu","reference_weight"))
    assert (train["TYPE"]==b"PSF").all() and len(train["TYPE"])==291181
    mags=train["common_mag0"]
    tx,ty=mags[:,0]-mags[:,1],mags[:,0]-train["label_mu"]
    w=train["reference_weight"]
    valid=(tx>=COLOR_EDGES[0])&(tx<COLOR_EDGES[-1])&(ty>=ABS_EDGES[0])&(ty<ABS_EDGES[-1])
    histories["train_count"]=bin2(tx,ty,(COLOR_EDGES,ABS_EDGES))
    histories["train_weight"]=bin2(tx,ty,(COLOR_EDGES,ABS_EDGES),w)
    val=FROZEN/"validation/final_roster.npz"
    stamp=val.with_name("complete.json")
    t=read(verified_input(val,stamp,json.loads(stamp.read_text())["roster"]),
           ("common_observed_r","common_mag0","probability","TYPE","gaia_geometry_quality","specdis_qualified","spdist_qualified"))
    keep=t["gaia_geometry_quality"]|t["specdis_qualified"]|t["spdist_qualified"]
    assert (t["TYPE"]==b"PSF").all()
    col=t["common_mag0"][:,0]-t["common_mag0"][:,1]
    histories["ref_count"]=bin2(t["common_observed_r"][keep],col[keep],target)
    histories["ref_weight"]=bin2(t["common_observed_r"][keep],col[keep],target,1/t["probability"][keep])
    csv_rows(DEST/"probability_sample.csv",audit)
    atomic_npz(DEST/"information_domain.npz",**histories,r_edges=R_EDGES,colour_edges=COLOR_EDGES,
        abs_edges=ABS_EDGES,roster_reference_n=int(keep.sum()),train_n=len(w),train_outside_n=int((~valid).sum()),
        train_outside_weight=w[~valid].sum(),measured_sample_n=sum(x["n"] for x in audit),measured_partitions=len(audit))
    finish("coverage",dict(sample=sha(sample),model=sha(marker),training=sha(b),validation=sha(stamp)),
        ["Fixed two-stage probability sample without reading raw sweeps. Survey hemisphere is the first-stage stratum.",
         "S density and PDF support plotted from the same probability sample; final qualified references are their weighted frame counts.",
         "Training Hess uses all 291181 frozen entries and their training weights."])


if __name__=="__main__":
    require_compute()
    run()
