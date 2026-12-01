"""Check compact products, compare reconstructed gates, and checksum the deliverable."""
from pathlib import Path
from hashlib import sha256
import json
import pandas as pd
import numpy as np
from PIL import Image

REPO=Path(__file__).resolve().parents[2]
TAB=REPO/"manifests/physical_priors_20261202"
FIG=REPO/"figures/physical_priors_20261202"


def document(name):
    return json.loads((TAB/name).read_text())


def check():
    checks=[]
    def verify(value,description):
        if not value:raise ValueError(description)
        checks.append(description)
    for name,digest in document("decision.json")["tables"].items():
        verify(sha256((TAB/name).read_bytes()).hexdigest()==digest,f"source receipt {name}")
    protocol=document("protocol.json")
    sources=document("source_products.json")
    for r in sources:
        verify(r["supported"]==r["n"]==protocol["rosters"][r["role"]]["n"],f"selected/source coverage {r['role']}")
    verify(len(sources)==7,"all evaluation roles")
    lf=pd.read_csv(TAB/"local_conditional_lf.csv.gz")
    verify(np.allclose(lf.groupby(["gr","rz","component"]).conditional.sum(),1),"local conditional luminosity distributions")
    obs=pd.read_csv(TAB/"observed_lf.csv.gz")
    verify(np.allclose(obs.groupby(["gr","rz","model"]).conditional.sum(),1),"observed conditional luminosity distributions")
    w=document("selection.json")
    verify(np.isclose(w["training_pool"],w["ipw"]) and sum(w["by_channel"]["fit"].values())==w["fitted"],"eligible and IPW counts")
    data=pd.read_csv(TAB/"faint_sources.csv.gz")
    verify(data.ls_id.is_unique and len(data)==6000 and data.common_observed_r.between(21,23,inclusive="left").all(),"true faint identities")
    sh=data[["delta_P_lt2","delta_P_2_5","delta_P_5_10","delta_P_ge10"]]
    verify(np.allclose(sh.sum(axis=1),0),"source shell deltas conserve probability")
    sens=(abs(data.delta_mu50)>=.5)|(abs(sh.iloc[:,2:].sum(axis=1))>=.20)
    verify(np.array_equal(sens,data.sensitive),"source sensitivity flag")
    verify(np.allclose(data.weight,1/(data.original_probability*data.new_probability)),"two-stage faint weights")
    for name in ("G","H"):
        verify(np.allclose(data[[name+"_P_"+k for k in ("dwarf","giant","intermediate")]].sum(axis=1),1),"source branch total "+name)
        verify((np.diff(data[[name+"_mu"+k for k in ("025","16","50","84","975")]].to_numpy(),axis=1)>=0).all(),"source quantile order "+name)
    migration=pd.read_csv(TAB/"migration.csv.gz")
    rev=migration[migration.response.str.startswith("assigned_5_10_from_")]
    by=rev.groupby(["role","model","reference","definition"])
    verify((by.size()==4).all() and np.allclose(by.fraction.sum(),1),"all four inverse shell contributions close")
    cl=pd.read_csv(TAB/"cluster_comparison.csv.gz")
    k=cl[(cl.role=="fixed_review_clusters")&(cl.model=="K")&(cl.r_low==20)]
    reach=(k.improvement_over_CM>=.10)&((k.score_change>0)|(k.halfmag_change>0))
    verify(len(k)==4 and document("decision.json")["K_pass"]==bool(sum(reach)>=3 and (k.improvement_over_CM>=-.05).all()),"four-cluster gate recomputed")
    for d in document("field_decision.json"):
        stats=d["global_low95"]>0 and (d["global_blocks"]<10 or (d["global_undefined_deletion"]==0 and d["global_delete_min"]>0))
        verify(d["passed"]==bool(stats and all(d["distance_guards"].values())),f"field gate {d['role']} {d['selection']} {d['contrast']}")
    p=pd.read_csv(TAB/"hsc_parent.csv")
    verify((p.matched==p.i_compact+p.i_extended+p.i_unknown).all(),"HSC source-level morphology counts close")
    h=pd.read_csv(TAB/"heldout_bands.csv.gz")
    verify(len(h[(h.domain=="compact")])==24 and ((h.center68<=h.center95)&(h.valid<=h.selected)).all(),"two fields x three bins x two bands x two models")
    for name in ("P1_luminosity_selection","P2_cluster_distances","P3_deep_held_bands"):
        verify((FIG/(name+".pdf")).read_bytes().startswith(b"%PDF-"),name+" PDF")
        with Image.open(FIG/(name+".png")) as im:
            verify(im.size[0]>=2100 and round(im.info["dpi"][0])==300,name+" PNG 300 dpi")
    resources=document("resources.json")
    verify(resources["allocated_core_hours"]<=48 and resources["max_requested_memory_GiB"]<=32,"allocated CPU and memory budget")
    tracked=sorted(x for folder in (TAB,FIG) for x in folder.glob("*") if x.is_file() and x.name!="validation.json")
    report=dict(passed=checks,count=len(checks),sha256={str(x.relative_to(REPO)):sha256(x.read_bytes()).hexdigest() for x in tracked})
    (TAB/"validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(len(checks),"checks across",len(tracked),"files")


if __name__=="__main__":check()
