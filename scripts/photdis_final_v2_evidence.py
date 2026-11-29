"""Bind exact chart windows and translate the identical deep-field spectral overlaps."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def deep_overlap(cache, result, scales):
    offsets=json.loads(scales.read_text())["offset_mu"]
    with (cache/"external_distance_overlap.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    for row in rows:
        delta=offsets.get(row["reference"],0.)
        row.update(reference_common_additive_mag=delta, common_median=float(row["median_hsc_minus_reference"])-delta,
                   scale_comparison="same_sources_same_HSC_modulus")
    result.mkdir(exist_ok=True,parents=True)
    with (result/"external_distance_overlap_common.csv").open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coverage():
    # Replay only the already-drawn cached partitions.
    from photdis.stage1 import hash_ids, require_compute
    from photdis_closeout_common import FROZEN, RESULT, csv_rows, read, sha, verified_input
    require_compute()
    receipt=FROZEN/"sample/complete.json"
    marked=receipt.with_name("partitions.json")
    paths={Path(v["path"]).parent.name:v for v in json.loads(verified_input(marked,receipt,json.loads(
                                      receipt.read_text())["partitions_sha256"]).read_text())}
    prior=RESULT/"coverage/probability_sample.csv"
    record=prior.with_name("complete.json")
    with verified_input(prior,record,json.loads(record.read_text())["outputs"][prior.name]).open() as stream:
        design=list(csv.DictReader(stream))

    def masks(x,y,xx,yy):
        xlow,xhigh,ylow,yhigh=x<xx[0],x>xx[1],y<yy[0],y>yy[1]
        m=~(xlow|xhigh|ylow|yhigh)
        return {"total":np.ones(len(x),bool),"display":m,"xlow":xlow,"xhigh":xhigh,"ylow":ylow,"yhigh":yhigh}

    def tally(name,x,y,w,xx,yy):
        m=masks(x,y,xx,yy)
        return dict(panel=name,**{f"N_{k}":int(v.sum()) for k,v in m.items()},
                    **{f"weight_{k}":float(w[v].sum()) for k,v in m.items()})

    stats={"Observed sample":[],"Distance-PDF support":[]}
    for row in design:
        entry=paths[row["partition"]]
        p=Path(entry["path"])
        a=read(verified_input(p,marked,entry["sha256"]),("ls_id","TYPE","common_observed_r","common_mag0"))
        production=FROZEN/"production/production"/p.parent.name
        mark=production/"complete.json"
        if sha(mark)!=row["production_receipt"]:
            raise ValueError("Coverage draw has a different production binding")
        b=read(production/"states.npz",("ls_id","TYPE","state"))
        np.testing.assert_array_equal(a["ls_id"],b["ls_id"])
        assert np.all(a["TYPE"]==b"PSF") and np.all(b["TYPE"]==b"PSF")
        n=int(row["n"])
        h=np.argpartition(hash_ids(a["ls_id"]+20261129),n-1)[:n]
        x=a["common_observed_r"][h]
        y=a["common_mag0"][h,0]-a["common_mag0"][h,1]
        ok=b["state"][h]>0
        assert ok.sum()==int(row["with_pdf"])
        w=np.full(n,float(row["weight"]))
        for key,sel in zip(stats,(np.ones(n,bool),ok)):
            stats[key].append(tally(key,x[sel],y[sel],w[sel],[14,23],[-.4,2.1]))
    output=[dict(panel=k,**{field:sum(row[field] for row in v) for field in v[0] if field!="panel"})
            for k,v in stats.items()]
    ref=FROZEN/"validation/final_roster.npz"
    mark=ref.with_name("complete.json")
    t=read(verified_input(ref,mark,json.loads(mark.read_text())["roster"]),
        ("TYPE","common_observed_r","common_mag0","probability","gaia_geometry_quality","specdis_qualified","spdist_qualified"))
    assert np.all(t["TYPE"]==b"PSF")
    j=t["gaia_geometry_quality"]|t["specdis_qualified"]|t["spdist_qualified"]
    output.append(tally("Distance references",t["common_observed_r"][j],t["common_mag0"][j,0]-t["common_mag0"][j,1],
                        1/t["probability"][j],[14,23],[-.4,2.1]))
    model=FROZEN/"model/freeze.json"
    train=FROZEN/"training"/(json.loads(model.read_text())["selected"]+".npz")
    z=read(train,("TYPE","common_mag0","label_mu","reference_weight"))
    assert np.all(z["TYPE"]==b"PSF")
    m=z["common_mag0"]
    output.append(tally("Training luminosity branches",m[:,0]-m[:,1],m[:,0]-z["label_mu"],z["reference_weight"],[-.4,2.1],[-4,17]))
    path=FROZEN.parent/"photdis_final_v2/coverage"
    path.mkdir(exist_ok=True,parents=True)
    csv_rows(path/"figure1_exact_windows.csv",output)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coverage",action="store_true")
    parser.add_argument("--cache",type=Path)
    parser.add_argument("--result",type=Path)
    parser.add_argument("--scales",type=Path)
    a=parser.parse_args()
    if a.coverage:
        coverage()
    else:
        deep_overlap(a.cache,a.result,a.scales)
