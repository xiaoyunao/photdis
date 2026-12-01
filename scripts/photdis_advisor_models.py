"""Fit frozen advisor comparisons and save role-bound distance histograms."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from multiprocessing import get_context
import os
from pathlib import Path
import resource
import time

import joblib
import numpy as np

from photdis.baseline_v0 import ADVISOR_FEATURES, HistogramQRF, band_noise
from photdis.baseline_v1 import support
from photdis.stage1 import require_compute
from photdis.unified_photometry import magnitudes, to_common
from photdis.unified_qrf import covariance_root, forecast, formal_error_features
from photdis_advisor_roster import CONFIG, PROTOCOL, take
from photdis_closeout_common import FROZEN, atomic_npz, csv_rows, read, save_json, sha, verified_input
from unified_sample_model import model_inputs
from unified_sample_training_pool import CHANNELS, CFG

BASE_MODELS = {"C":("C","all"),"M":("M","all"),"CM":("CM","all"),"CME":("CME","all"),
               "W-C":("C","q12"),"W-C1":("C1","q12"),"W-C12":("C12","q12")}
EXTRAS = {"Q1-C":("C","q1"),"Q1-C1":("C1","q1"),"Q12-CM":("CM","q12"),
          "Q12-CM1":("CM1","q12"),"Q12-CM12":("CM12","q12")}
STRESS = {f"{arm}-K{k}":(arm,k) for k in range(1,5) for arm in ("C","CM")}
RECORDS = ("mu","mass","mu_edges","ambiguous","rejected")


def receipt_read(output, role):
    receipt = output / "roster/roster_receipt.json"
    record = json.loads(receipt.read_text())
    assert record["protocol"] == sha(CONFIG)
    entry = record["roles"][role]
    t = read(verified_input(receipt.parent/f"{role}.npz",receipt, entry["sha256"]))
    assert (t["TYPE"] == b"PSF").all()
    return t, entry


def training_draw(t, instance, transform):
    counter = PROTOCOL["training_noise"]["first_counter"] + instance*10000
    ids = t["identity"]
    flux = t["flux"].astype("f8")
    sigma = 1/np.sqrt(t["flux_ivar"].astype("f8"))
    err = band_noise(ids,counter,8)
    draw = flux + sigma*err[:,:3]
    bad = (draw <= 0).any(axis=1)
    initial = bad.copy()
    redraws = 0
    repetition = 0
    while bad.any():
        repetition += 1
        redraws += int(bad.sum())
        draw[bad] = flux[bad] + sigma[bad]*band_noise(ids[bad],counter+repetition,3)
        bad = (draw <= 0).any(axis=1)
    optical = magnitudes(draw, t["mw_transmission"])
    north = t["north"]
    optical[north] = to_common(optical[north], transform[0]) + err[north,3:6] @ covariance_root(transform[1]).T
    truth = t["label_mu"].astype("f8") + t["label_sigma_mu"]*err[:,6]
    gaia = t["chosen"] == CHANNELS.index("gaia")
    parallax = t["gaia_parallax_corrected"][gaia].astype("f8")
    gaia_error = t["gaia_parallax_error"][gaia].astype("f8")
    noisy = parallax + gaia_error*err[gaia,6]
    assert np.all(noisy>0), "Non-positive high-S/N Gaia draw"
    truth[gaia] = 10 - 5*np.log10(noisy)
    return optical, truth, dict(redrawn_sources=int(initial.sum()), redraw_attempts=redraws,
                                gaia_formal_sigma=int(gaia.sum()), conditional_positive_grz=True)


def ir_input(schema, t):
    n = int(schema.endswith("1")) + 2*int(schema.endswith("12"))
    return tuple(t[f"wise_{k}"][:,:n] for k in ("flux","flux_ivar","mw_transmission")) if n else None


def inputs(schema, optical, t):
    if schema == "CME":
        return np.column_stack((optical, formal_error_features(t["flux"],t["flux_ivar"])))
    ir = ir_input(schema, t)
    return np.column_stack((optical,magnitudes(ir[0],ir[2]))) if ir else optical


def settings(name):
    if name in STRESS:
        return STRESS[name][0],"all",STRESS[name][1]
    schema,sample = (BASE_MODELS | EXTRAS)[name]
    return schema,sample,0


def fit(output, name, workers, full):
    schema,sample,instance = settings(name)
    dest = output/"models"/f"{name}.joblib"
    rec = dest.with_suffix(".json")
    if dest.exists() or rec.exists():
        assert dest.exists() and rec.exists()
        record = json.loads(rec.read_text())
        assert record["protocol"] == sha(CONFIG) and record["roster_sha256"] == full[1]["sha256"]
        verified_input(dest,rec,record["model_sha256"])
        return joblib.load(dest), record
    t = full[0]
    if sample != "all":
        t = take(t,t[sample])
    dest.parent.mkdir(parents=True,exist_ok=True)
    transform, binding = model_inputs()
    start = time.perf_counter()
    optical = t["common_mag0"]
    truth = t["label_mu"]
    noise = {}
    if instance:
        optical, truth, noise = training_draw(t,instance,transform)
    target = optical[:,0] - truth
    x = inputs(schema,optical,t)
    assert np.isfinite(x).all() and np.isfinite(target).all()
    model = HistogramQRF(len(ADVISOR_FEATURES[schema]), seed=CFG["train_seed"], feature_schema=schema,
                         max_features=1)
    model.forest.n_jobs = workers
    model.fit(x, target, t["class_label"], sample_weight=t["weight"])
    model.forest.n_jobs = 1
    model.training_identity,model.training_LSID = t["identity"],t["ls_id"]
    model.app_sample, model.noise_instance = sample, instance
    tmp = dest.with_suffix(".tmp")
    joblib.dump(model,tmp)
    tmp.replace(dest)
    record = dict(model=name,schema=schema,features=ADVISOR_FEATURES[schema],sample=sample,
                  noise_instance=instance,n=len(x), protocol=sha(CONFIG),roster_sha256=full[1]["sha256"],
                  identity_sha256=sha256(t["identity"].tobytes()).hexdigest(),
                  target_sha256=sha256(target.tobytes()).hexdigest(),
                  measurement_sha256=sha256(optical.tobytes()).hexdigest(),
                  weight_sha256=sha256(t["weight"].tobytes()).hexdigest(),
                  transform_sha256=binding,model_sha256=sha(dest),reference_label_sha256=sha256(truth.tobytes()).hexdigest(),
                  unique_tree_nodes=[int(tree.tree_.node_count) for tree in model.forest.estimators_],
                  support_radius=model.radius,weighted_n=float(t["weight"].sum()),
                  seconds=time.perf_counter()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  job=os.environ.get("SLURM_JOB_ID"), **noise)
    save_json(rec,record)
    return model, record


def section(positions):
    model,t,transform,diagnostic = _RUN
    ir = ir_input(model.feature_schema, take(t,positions)) if model.feature_schema in ("C1","C12","CM1","CM12") else None
    pred = forecast(model, *(t[k][positions] for k in ("flux","flux_ivar","mw_transmission","identity","north")),
                    *transform, draws=PROTOCOL["application_draws"], wise=ir, diagnostic=diagnostic)
    return dict(row=positions[pred["rows"]],support=pred["supported"], **{k:pred[k] for k in RECORDS})


def predict(output, model, rec, role, workers, *, diagnostic=False, nominal_rows=None):
    y, binding = receipt_read(output,role)
    name = rec["model"]
    root = output/"predictions"/role
    root.mkdir(parents=True,exist_ok=True)
    dest = root/f"{name}.npz"
    receipt = dest.with_suffix(".json")
    if receipt.exists():
        info = json.loads(receipt.read_text())
        assert info["model_sha256"] == rec["model_sha256"] and info["roster_sha256"] == binding["sha256"]
        assert info["nominal_rows"] == (None if nominal_rows is None else sha256(nominal_rows.tobytes()).hexdigest())
        return
    if role != "coverage" and np.intersect1d(model.training_identity,y["identity"]).size:
        raise ValueError("A predicted reference identity overlaps the fit")
    asked = np.ones(len(y["ls_id"]),bool) if model.app_sample=="all" else y[model.app_sample].copy()
    if nominal_rows is not None:
        asked[:] = False
        asked[nominal_rows] = True
    idx = np.flatnonzero(asked)
    predicted = np.zeros(len(asked),bool)
    start = time.monotonic()
    if role=="coverage":
        for p in np.array_split(idx, max(1,(len(idx)+4095)//4096)):
            if len(p):
                z = take(y,p)
                predicted[p] = support(model,inputs(model.feature_schema,z["common_mag0"],z))
        atomic_npz(dest, ls_id=y["ls_id"],TYPE=y["TYPE"],asked=asked,supported=predicted)
        numeric = None
    else:
        global _RUN
        _RUN = (model,y,model_inputs()[0],diagnostic)
        batches = [idx[j:j+384] for j in range(0,len(idx),384)]
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
            pieces=list(pool.map(section,batches,chunksize=1))
        _RUN=None
        if pieces:
            predicted[idx] = np.concatenate([p["support"] for p in pieces])
            z = {k:np.concatenate([p[k] for p in pieces]) for k in ("row",*RECORDS)}
        else:
            z=dict(row=np.empty(0,"i8"),mu=np.empty((0,5)),mass=np.empty((0,len(model.centers)),"f4"),
                   mu_edges=np.empty((0,len(model.edges))),ambiguous=np.empty(0,bool),rejected=np.empty(0,"u2"))
        numeric=len(z["row"])
        assert numeric >= predicted.sum() if diagnostic else numeric == predicted.sum()
        np.testing.assert_allclose(z["mass"].sum(axis=1,dtype="f8"),1,atol=1e-7,rtol=0)
        atomic_npz(dest, ls_id=y["ls_id"],TYPE=y["TYPE"],asked=asked,supported=predicted, **z)
    info=dict(model=name,role=role,requested=int(asked.sum()),supported=int(predicted.sum()),numeric_pdfs=numeric,
              diagnostic=diagnostic,nominal_rows=None if nominal_rows is None else sha256(nominal_rows.tobytes()).hexdigest(),
              model_sha256=rec["model_sha256"],roster_sha256=binding["sha256"],
              seconds=time.monotonic()-start,job=os.environ.get("SLURM_JOB_ID"),sha256=sha(dest))
    save_json(receipt,info)
    print(info,flush=True)


def run(output, model_names, stage, workers):
    allowed=set(BASE_MODELS) | set(STRESS)
    if stage in ("extensions","review"):
        gate=output/("decision.json" if stage=="extensions" else "review_freeze.json")
        decision=json.loads(gate.read_text())
        assert decision["protocol"] == sha(CONFIG)
        allowed.update(decision["additional_models"])
    assert set(model_names) <= allowed
    full=receipt_read(output,"training")
    for name in model_names:
        if stage=="review":
            if not (output/"models"/f"{name}.json").exists():
                raise ValueError("All model fits must exist before fixed review")
            assert sha(output/"models"/f"{name}.json")==decision["model_receipts"][name]
        model, rec=fit(output,name,workers,full)
        if stage=="fit":
            continue
        prefix="fixed_review" if stage=="review" else "development"
        for suffix in ("fields","clusters"):
            role=f"{prefix}_{suffix}"
            diagnostic=name in STRESS
            nominal_rows=None
            if diagnostic:
                path=output/"predictions"/role
                with np.load(path/"C.npz") as c, np.load(path/"CM.npz") as cm, np.load(path/"M.npz") as m:
                    nominal_rows=np.flatnonzero(c["supported"] & cm["supported"] & m["supported"])
            predict(output,model,rec,role,workers,diagnostic=diagnostic,nominal_rows=nominal_rows)
        if name not in STRESS and stage!="review":
            predict(output,model,rec,"coverage",workers)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("stage", choices=("fit","development","extensions","review"))
    parser.add_argument("models",nargs="+")
    parser.add_argument("--workers",type=int,default=10)
    args=parser.parse_args()
    require_compute()
    run(args.output,args.models,args.stage,args.workers)
