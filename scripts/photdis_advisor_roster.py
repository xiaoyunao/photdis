"""Bind the pre-existing Photdis training, reference and representative rows."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path

import fitsio
import numpy as np

from photdis.stage1 import hash_ids, legacy_ids, require_compute
from photdis_closeout_common import FROZEN, atomic_npz, csv_rows, read, save_json, sha, verified_input
from photdis_closeout_systems import CLUSTER_PREFIX, cluster_recovery, member_inputs
from unified_sample_training_pool import CHANNELS, selected_labels

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT/"configs/advisor_comparison_20261201.json"
PROTOCOL = json.loads(CONFIG.read_text())
R_LIMIT = PROTOCOL["max_common_observed_r_exclusive"]
PHOTO = ("ls_id", "TYPE", "source_id", "RA", "DEC", "l", "b", "north", "sky_block", "sky_role",
         "common_observed_r", "common_mag0", "flux", "flux_ivar", "mw_transmission", "MASKBITS", "row")
REF = ("ls_id", "identity", "TYPE", "reference_role", "class_label", "feh", "logg", "specdis_teff", "spdist_teff",
       "gaia_geometry_quality", "gaia_signed_quality", "gaia_parallax_corrected", "gaia_parallax_error",
       "specdis_qualified", "spdist_qualified", *(f"{band}_{quantity}" for band in CHANNELS for quantity in ("mu","sigma_mu")))
WISE = ("FLUX", "FLUX_IVAR", "MW_TRANSMISSION", "NOBS", "WISEMASK", "FRACFLUX", "RCHISQ")
FIT_KEYS = ("RELEASE", "BRICKID", "OBJID", "TYPE", "MASKBITS", "REF_CAT", "REF_ID")
SCOPES = ("training", "development_fields", "fixed_review_fields", "development_clusters", "fixed_review_clusters", "coverage")


def quality(flux, ivar, transmission, nobs, wisemask, fracflux):
    q = PROTOCOL["wise"]
    snr = flux * np.sqrt(np.where(ivar > 0, ivar, np.nan))
    return (np.isfinite(flux) & np.isfinite(ivar) & (ivar > 0) & np.isfinite(transmission) & (transmission > 0)
            & (transmission <= 1) & (nobs >= q["min_nobs"]) & (wisemask == q["mask_required"])
            & np.isfinite(fracflux) & (fracflux < q["max_fracflux_exclusive"]) & (snr >= q["min_snr"]))


def take(t, mask):
    return {k:v[mask] for k,v in t.items()}


def row_lookup(t, sorted_ids):
    rid = t["ls_id"]
    j = np.searchsorted(sorted_ids, rid)
    valid = j < len(sorted_ids)
    valid[valid] &= sorted_ids[j[valid]] == rid[valid]
    return valid, j


def native(path, photo):
    p = Path(path)
    meta = json.loads((FROZEN/"native"/photo["partition"][0]/"complete.json").read_text())
    source = meta["binding"]["source"] if "binding" in meta else meta["source"]
    assert str(p) == source["path"]
    stat = p.stat()
    assert stat.st_size == source["bytes"] and stat.st_mtime_ns == source["mtime_ns"]
    j = photo["row"]
    requested = [*FIT_KEYS, *(f"{q}_{band}" for q in WISE for band in ("W1","W2"))]
    with fitsio.FITS(p) as f:
        actual = {n.upper():n for n in f[1].get_colnames()}
        if any(key not in actual for key in FIT_KEYS):
            raise ValueError(f"Native identity/quality columns missing from {p}")
        data = f[1].read(columns=[actual[key] for key in requested if key in actual], rows=j)
    ids = legacy_ids({key:data[actual[key]] for key in FIT_KEYS[:3]})
    np.testing.assert_array_equal(photo["ls_id"], ids)
    np.testing.assert_array_equal(photo["MASKBITS"], data[actual["MASKBITS"]])
    assert (np.char.strip(data[actual["TYPE"]].astype("S4")) == b"PSF").all()
    gaia = np.char.strip(data[actual["REF_CAT"]].astype("S2")) == b"G3"
    np.testing.assert_array_equal(photo["source_id"], np.where(gaia, data[actual["REF_ID"]], 0))
    for quantity in WISE:
        key = quantity.lower()
        vals = []
        for band in ("W1", "W2"):
            field = f"{quantity}_{band}"
            missing = -1 if quantity in ("WISEMASK", "NOBS") else np.nan
            vals.append(data[actual[field]] if field in actual else np.full(len(j), missing))
        photo[f"wise_{key}"] = np.column_stack(vals).astype("i4" if quantity in ("WISEMASK","NOBS") else "f4")
    phot_quality = quality(*(photo[f"wise_{key}"] for key in ("flux","flux_ivar","mw_transmission","nobs","wisemask","fracflux")))
    photo["q1"], photo["q12"] = phot_quality[:,0], phot_quality.all(axis=1)
    photo["wise_snr"] = photo["wise_flux"]*np.sqrt(np.where(photo["wise_flux_ivar"] > 0, photo["wise_flux_ivar"], np.nan))
    return photo


def extract_part(task):
    sample, registry, coverage, cluster_ids = task
    photo_path = Path(sample["path"])
    name = photo_path.parent.name
    candidate = []
    ref = None
    if registry:
        source = Path(registry["path"])
        ref = read(verified_input(source, FROZEN/"training/registry.json", registry["sha256"]), REF)
        eligible, _ = row_lookup(ref, _FIELDS)
        candidate.append(ref["ls_id"][eligible])
        ref = take(ref, eligible)
    if len(cluster_ids):
        candidate.append(cluster_ids)
    if not any(len(v) for v in candidate) and coverage is None:
        return None
    t = read(verified_input(photo_path, FROZEN/"sample/partitions.json", sample["sha256"]), PHOTO)
    r_select = t["common_observed_r"] < R_LIMIT
    sample_weight = np.zeros(len(r_select))
    if coverage is not None:
        n = int(coverage["n"])
        assert len(r_select) == int(coverage["whole_rows"])
        h = hash_ids(t["ls_id"] + 20261129)
        sample_weight[np.argpartition(h, n-1)[:n]] = float(coverage["weight"])
    identity = np.where(t["source_id"] > 0, t["source_id"], -t["ls_id"])
    union = np.isin(t["ls_id"], np.concatenate(candidate)) if candidate else np.zeros(len(r_select), bool)
    keep = r_select & (union | (sample_weight > 0))
    if not keep.any():
        return None
    p = take(t, keep)
    assert (p["TYPE"] == b"PSF").all()
    p.update(partition=np.full(len(p["row"]), name), coverage_weight=sample_weight[keep], identity=identity[keep])
    source = FROZEN/"native"/name/"complete.json"
    binding = json.loads(source.read_text())
    raw = binding.get("binding", binding)["source"]["path"]
    return native(raw, p), ref


def source_checks(t, roster):
    assert len(np.unique(t["ls_id"])) == len(t["ls_id"])
    assert (t["TYPE"] == b"PSF").all() and (t["common_observed_r"] < R_LIMIT).all()
    order = np.argsort(t["ls_id"])
    ref = np.searchsorted(t["ls_id"][order], roster["ls_id"])
    np.testing.assert_array_equal(t["ls_id"][order[ref]], roster["ls_id"])
    assert len(t["ls_id"]) and t["ls_id"].dtype == roster["ls_id"].dtype == np.dtype("int64")
    return take(t, order[ref])


def bind_rosters(output, workers):
    if (output/"roster_receipt.json").exists():
        raise ValueError("Use the existing frozen roster receipt or a new output directory")
    output.mkdir(parents=True, exist_ok=True)
    from multiprocessing import get_context
    mf = FROZEN/"model/freeze.json"
    record = json.loads(mf.read_text())
    selected = record["selected"]
    spec = record["candidates"][selected]
    train_path = verified_input(FROZEN/"training"/f"{selected}.npz", mf, spec["raw_roster_sha256"])
    train_all = read(train_path)
    assert len(train_all["identity"]) == 291181
    train = take(train_all, train_all["common_observed_r"] < R_LIMIT)
    validate = FROZEN/"validation/complete.json"
    dev_path = verified_input(mf.with_name("model_selection_roster.npz"), mf, record["development_roster_sha256"])
    eval_path = verified_input(validate.with_name("final_roster.npz"), validate, json.loads(validate.read_text())["roster"])
    dev, final = (read(path, ("ls_id","identity","common_observed_r","probability","reference_role")) for path in (dev_path,eval_path))
    dev, final = (take(t,t["common_observed_r"]<R_LIMIT) for t in (dev,final))
    assert (dev["reference_role"] == 2).all() and (final["reference_role"] == 3).all()
    prior = ROOT/"manifests/scientific_closeout_20261129"
    cluster_record = json.loads((prior/"systems/complete.json").read_text())
    original = member_inputs()
    original_digest = sha(FROZEN/"systems/roster.json")
    assert original_digest == cluster_record["inputs"]["original_membership"]
    scales = {name:(np.median(original["mu"][original["system"]==name]),
                    np.median(original["scale_common_sigma"][original["system"]==name])) for name in CLUSTER_PREFIX}
    cluster, cluster_report, archive_hash = cluster_recovery(original, scales, train_all["identity"])
    assert archive_hash == cluster_record["inputs"]["cluster_archive"]
    cluster = take(cluster, ~cluster["in_common_training"] & (cluster["common_observed_r"] < R_LIMIT))
    cluster["identity"] = cluster["source_id"]
    grouped = {p:cluster["ls_id"][cluster["partition"] == p] for p in np.unique(cluster["partition"])}
    global _FIELDS
    _FIELDS = np.sort(np.concatenate([t["ls_id"] for t in (train, dev, final)]))
    assert len(_FIELDS) == len(np.unique(_FIELDS))
    coverage_path = prior/"coverage/probability_sample.csv"
    with verified_input(coverage_path, prior, json.loads((prior/"coverage/complete.json").read_text())["outputs"][coverage_path.name]).open() as f:
        coverage = {row["partition"]:row for row in csv.DictReader(f)}
    registry_path = FROZEN/"training/registry.json"
    tr = json.loads((registry_path.parent/"complete.json").read_text())
    registry = {Path(x["path"]).stem:x for x in json.loads(verified_input(registry_path, mf, tr["registration_sha256"]).read_text())}
    sm = FROZEN/"sample/complete.json"
    sp = verified_input(sm.with_name("partitions.json"), sm, json.loads(sm.read_text())["partitions_sha256"])
    rosters = []
    references = []
    tasks = []
    for source in json.loads(sp.read_text()):
        n = Path(source["path"]).parent.name
        if source["counts"]["sample"]:
            tasks.append((source, registry.get(n), coverage.get(n), grouped.get(n,np.empty(0,"i8"))))
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("fork")) as pool:
        for other in pool.map(extract_part,tasks,chunksize=3):
            if other is not None:
                photo, ref = other
                rosters.append(photo)
                if ref is not None and len(ref["ls_id"]):
                    references.append(ref)
    all_photo = {key:np.concatenate([row[key] for row in rosters]) for key in rosters[0]}
    all_ref = {key:np.concatenate([row[key] for row in references]) for key in references[0]}
    offsets_path = verified_input(registry_path.with_name("scales.json"), mf, tr["scales"])
    offsets = json.loads(offsets_path.read_text())["offset_mu"]
    parts = {}
    for name, old in zip(SCOPES, (train,dev,final,take(cluster,cluster["system"]=="M5"),take(cluster,cluster["system"]!="M5"))):
        photo = source_checks(all_photo, old)
        np.testing.assert_array_equal(photo["identity"], old["identity"])
        if "fields" in name or name == "training":
            ref = source_checks(all_ref | {"common_observed_r":source_checks(all_photo, all_ref)["common_observed_r"]}, old)
            ref.pop("common_observed_r")
            label, mu, sigma = selected_labels(ref,offsets)
            if name == "training":
                np.testing.assert_array_equal(old["label_source"], label)
                np.testing.assert_allclose(old["label_mu"], mu)
                np.testing.assert_allclose(old["label_sigma_mu"], sigma)
            photo.update(ref, chosen=label, label_mu=mu, label_sigma_mu=sigma, weight=old.get("reference_weight",1/old.get("probability",np.ones(len(mu)))))
        else:
            photo.update({k:old[k] for k in ("system","mu","scale_common_sigma","phase","p_member")})
        parts[name] = photo
    parts["coverage"] = take(all_photo,all_photo["coverage_weight"]>0)
    used_roles = np.concatenate([parts[name]["identity"] for name in SCOPES[:-1]])
    assert len(np.unique(used_roles)) == len(used_roles)
    for name in SCOPES[1:-1]:
        assert not np.intersect1d(train_all["identity"],parts[name]["identity"]).size
    receipt = {}
    for name, rows in parts.items():
        path = output / f"{name}.npz"
        atomic_npz(path,**rows)
        receipt[name] = dict(n=len(rows["ls_id"]),sha256=sha(path),identity_sha256=__import__("hashlib").sha256(rows["identity"].tobytes()).hexdigest(),
                             q1=int(rows["q1"].sum()),q12=int(rows["q12"].sum()))
    csv_rows(output/"cluster_roster_coverage.csv",cluster_report)
    save_json(output/"roster_receipt.json",dict(protocol=sha(CONFIG),entry=sha(Path(__file__)),published_training=sha(train_path),
              published_model=spec["model_sha256"], reference_offsets=offsets, roles=receipt, sample_index=sha(sp),
              registry=sha(registry_path), source_dev=sha(dev_path), source_final=sha(eval_path),
              source_coverage=sha(coverage_path), source_external=archive_hash))
    print(receipt,flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    require_compute()
    bind_rosters(args.output,args.workers)
