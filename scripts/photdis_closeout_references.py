"""Estimate held-out reference-frame performance without recomputing production."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json

import numpy as np
from scipy.special import log_ndtr, logsumexp, ndtr

from photdis.stage1 import require_compute
from photdis.v3.metrics import histogram_parallax
from release_readiness_archive import PRODUCTS, query_ids
from unified_sample_population import GROUPS, phase_group
from unified_sample_production import histogram_cdf
from unified_sample_references import C
from unified_sample_training_pool import index
from photdis_closeout_common import (CFG, COLOUR, FROZEN, R, RESULT, atomic_npz, block_draws, csv_rows,
                                    ess, finish, interval, quantile, read, sha, validation, verified_input)

DEST = RESULT / "references"
QUALIFIED = {"gaia": "gaia_geometry_quality", "specdis": "specdis_qualified", "spdist": "spdist_qualified"}
METRICS = ("bias_mu", "nmad_mu", "relative_bias", "relative_nmad", "severe_fraction",
           "width68", "width95", "center68", "center95")
METHODS = ("qrf", "simple", "bj", "historical")


def bibliographic_bj(t):
    """Exact EDR3 identity, reusing archived data before querying missing IDs."""
    ids = np.unique(t["identity"][t["identity"] > 0]).astype("i8")
    out = DEST / "bailer_jones.npz"
    marker = out.with_suffix(".json")
    if marker.exists():
        prior = json.loads(marker.read_text())
        frozen = read(verified_input(out, marker, prior["sha256"]))
        np.testing.assert_array_equal(ids, frozen["query_ids"])
    else:
        frozen = {"query_ids": ids, "bj_kpc": np.full((len(ids), 3), np.nan), "linked": np.zeros(len(ids), bool)}
        cache = FROZEN.parent / "release_readiness/archives/bailer_jones"
        sources = [cache]
        sources.extend(FROZEN.parent.glob("*/benchmark/archives/bailer_jones"))
        receipts = {}
        for p in sources:
            stamp = p / "complete.json"
            if not stamp.exists():
                continue
            q = p / "matched.npz"
            receipt = json.loads(stamp.read_text())
            a = read(verified_input(q, stamp, receipt["outputs"][q.name]), ("source_id", "BJ_photogeometric"))
            order = np.argsort(a["source_id"])
            found = index(a["source_id"][order], ids)
            replace = (found >= 0) & ~frozen["linked"]
            frozen["bj_kpc"][replace] = a["BJ_photogeometric"][order[found[replace]]]
            frozen["linked"][replace] = True
            receipts[str(stamp)] = sha(stamp)
        cached = int(frozen["linked"].sum())
        missing = np.flatnonzero(~frozen["linked"])
        url, table, factor, fields = PRODUCTS["bailer_jones"]
        columns = fields["BJ_photogeometric"]
        pending = [missing[j:j + 5000] for j in range(0, len(missing), 5000)]
        cache = DEST / "bj_batches"
        cache.mkdir(exist_ok=True)
        def fetch(job):
            i, take = job
            path = cache / f"{i:03}.npz"
            stamp = path.with_suffix(".json")
            if stamp.exists():
                record = json.loads(stamp.read_text())
                a = read(verified_input(path, stamp, record["sha256"]))
                np.testing.assert_array_equal(ids[take], a["submitted"])
                return a, record
            result, query, h = query_ids(ids[take], url, table, columns)
            sid = np.asarray(result["source_id"], dtype="i8")
            if len(sid) != len(np.unique(sid)) or not np.isin(sid, ids[take]).all():
                raise ValueError("Unexpected Gaia identities returned by the public BJ archive")
            values = np.column_stack([np.ma.asarray(result[k], dtype="f8").filled(np.nan) for k in columns]) * factor
            a = dict(source_id=sid, bj_kpc=values, submitted=ids[take])
            atomic_npz(path, **a)
            record = dict(sha256=sha(path), submitted=len(take), returned=len(sid), adql=query, response_sha256=h)
            stamp.write_text(json.dumps(record, indent=2) + "\n")
            print("BJ batch", i, len(sid), "of", len(take), flush=True)
            return a, record
        with ThreadPoolExecutor(max_workers=2) as pool:
            records = []
            for a, rec in pool.map(fetch, enumerate(pending)):
                i = np.searchsorted(ids, a["source_id"])
                frozen["bj_kpc"][i] = a["bj_kpc"]
                frozen["linked"][i] = True
                records.append(rec)
        atomic_npz(out, **frozen)
        marker.write_text(json.dumps(dict(sha256=sha(out), cached=cached, requested=len(ids),
                                          matched=int(frozen["linked"].sum()), exact_source=table,
                                          archived_receipts=receipts, queries=records), indent=2) + "\n")
    j = index(ids, t["identity"])
    bj = np.full((len(j), 5), np.nan)
    ok = j >= 0
    distances = frozen["bj_kpc"][j[ok]]
    valid = np.all(distances > 0, axis=1) & np.all(np.diff(distances, axis=1) >= 0, axis=1)
    bj[np.flatnonzero(ok)[valid], 1:4] = 10 + 5 * np.log10(distances[valid])
    return bj, marker


def moments(q, mu, w):
    if not len(w) or not np.any(w):
        return np.full(len(METRICS), np.nan)
    d = q[:, 2] - mu
    rel = np.expm1(d * (np.log(10) / 5))
    def center(s):
        mid = quantile(s, w, [.5])[0]
        return mid, 1.4826 * quantile(np.abs(s - mid), w, [.5])[0]
    bias, nmad = center(d)
    rel_bias, rel_nmad = center(rel)
    def average(a, finite):
        return float(np.average(a[finite], weights=w[finite])) if w[finite].sum() else np.nan
    inside68 = np.isfinite(q[:, 1]) & np.isfinite(q[:, 3])
    inside95 = np.isfinite(q[:, 0]) & np.isfinite(q[:, 4])
    return np.array([bias, nmad, rel_bias, rel_nmad, np.average(abs(d) > 1., weights=w),
                     quantile(q[:, 3] - q[:, 1], w, [.5])[0], quantile(q[:, 4] - q[:, 0], w, [.5])[0],
                     average((q[:, 1] <= mu) & (mu <= q[:, 3]), inside68),
                     average((q[:, 0] <= mu) & (mu <= q[:, 4]), inside95)])


def compare(t, pred, scales):
    pred_valid = {k: np.isfinite(v[:, 2]) for k, v in pred.items()}
    r = t["common_observed_r"]
    colour = t["common_mag0"][:, 0] - t["common_mag0"][:, 1]
    phase = phase_group(t)
    base = 1 / t["probability"]
    north = t["north"]
    r_cells = [(lo, hi) for lo, hi in zip(R[:-1], R[1:])]
    cuts = [("all", "all", np.ones(len(r), bool))]
    cuts += [("magnitude", f"{lo:g}:{hi:g}", (r >= lo) & (r < hi)) for lo, hi in r_cells]
    cuts += [("reddening", f"{lo:g}:{hi:g}", (t["EBV"]>=lo)&(t["EBV"]<hi)) for lo,hi in zip([0,.03,.06],[.03,.06,.1])]
    cuts += [("latitude", f"{lo:g}:{hi:g}", (abs(t["b"])>=lo)&(abs(t["b"])<hi)) for lo,hi in zip([0,15,30,60],[15,30,60,91])]
    for lo, hi in r_cells:
        a = (r >= lo) & (r < hi)
        cuts += [("magnitude_population", f"{lo:g}:{hi:g}/{label}", a & (phase == j)) for j, label in enumerate(GROUPS)]
        cuts += [("magnitude_colour", f"{lo:g}:{hi:g}/{cl:g}:{ch:g}", a & (colour >= cl) & (colour < ch))
                 for cl, ch in zip(COLOUR[:-1], COLOUR[1:])]
    rows, paired = [], []
    for ref, field in QUALIFIED.items():
        mu = t[f"{ref}_mu"]
        reference = t[field] & np.isfinite(mu)
        legacy = (r>=18)&(r<20)&(mu>=10+5*np.log10(2))&(mu<10+5*np.log10(5))
        legacy &= (t["class_label"]==0) & t["gaia_signed_quality"] & ~t["gaia_geometry_quality"]
        cells = cuts if ref == "gaia" else [*cuts, ("legacy_bright_weak_geometry_dwarfs", "2:5 kpc", legacy)]
        for side, region in (("all", np.ones(len(r), bool)), ("north", north), ("south", ~north)):
            for coord, cell, eligible in cells:
                sources = np.flatnonzero(region & eligible & reference)
                if not len(sources):
                    continue
                for scale, offset in (("published", 0.), ("common", scales[ref])):
                    standard = mu + offset
                    for cohort, arms in (("own", METHODS), ("primary_common", METHODS[:3]),
                                         ("previous_common", ("qrf","simple","historical"))):
                        matched = np.logical_and.reduce([pred_valid[m][sources] for m in arms])
                        for arm in arms:
                            use = pred_valid[arm][sources] if cohort == "own" else matched
                            j = sources[use]
                            for design in ("roster_equal", "reference_ipw"):
                                w = np.ones(len(j)) if design == "roster_equal" else base[j]
                                stats = moments(pred[arm][j], standard[j], w)
                                rows.append(dict(reference=ref, region=side, coordinate=coord, cell=cell,
                                    reference_scale=scale, cohort=cohort, method=arm, design=design,
                                    eligible=len(sources), n=len(j), unsupported=len(sources)-int(pred_valid[arm][sources].sum()),
                                    outside_common=len(sources)-len(j), ess=ess(w), blocks=len(np.unique(t["sky_block"][j])),
                                    estimated_eligible_weight=float(base[sources].sum()), estimated_supported_weight=float(base[j].sum()),
                                    **dict(zip(METRICS, stats))))
                        important = coord in ("all", "magnitude", "legacy_bright_weak_geometry_dwarfs") and scale == "common"
                        if not important or cohort == "own":
                            continue
                        j = sources[matched]
                        if len(j) < 2:
                            continue
                        blocks, inv, draws = block_draws(t["sky_block"][j])
                        w = base[j]
                        boot = []
                        for arm in arms:
                            q = pred[arm][j]
                            boot.append(np.array([moments(q, standard[j], w*d[inv]) for d in draws]) if len(blocks)>1
                                        else np.full((len(draws),len(METRICS)), np.nan))
                        point = [moments(pred[arm][j], standard[j], w) for arm in arms]
                        for k, arm in enumerate(arms):
                            comparison = arm if k == 0 else f"qrf_minus_{arm}"
                            center = point[k] if k == 0 else point[0]-point[k]
                            draws_pair = boot[k] if k == 0 else boot[0]-boot[k]
                            for n, name in enumerate(METRICS):
                                lo, hi = interval(draws_pair[:, n])
                                paired.append(dict(reference=ref, region=side, coordinate=coord, cell=cell,
                                    reference_scale=scale, cohort=cohort, comparison=comparison, metric=name,
                                    n=len(j), ess=ess(w), blocks=len(blocks), point=center[n], lower95=lo, upper95=hi))
    return rows, paired


def reference_pdf(t, z, scales):
    k = z["supported_rows"]
    edges, mass = z["qrf_mu_edges"], z["qrf_mass"]
    r, base = t["common_observed_r"][k], 1 / t["probability"][k]
    outputs, pit_hist = [], []
    for name, field in QUALIFIED.items():
        m0, sigma = t[f"{name}_mu"][k], t[f"{name}_sigma_mu"][k]
        allowed = np.flatnonzero(t[field][k] & np.isfinite(m0) & (sigma > 0))
        for scale, offset in (("published", 0.), ("common", scales[name])):
            m = m0 + offset
            p = z["qrf"][k]
            values = {"reference_center_PIT": np.full(len(k),np.nan), "reference_convolved_log_score": np.full(len(k),np.nan)}
            for tag, low, high in (("68",1,3),("95",0,4)):
                values[f"reference_error_interval_mass{tag}"] = np.where(np.isin(np.arange(len(k)), allowed),
                         ndtr((p[:,high]-m)/sigma)-ndtr((p[:,low]-m)/sigma), np.nan)
                values[f"reference_center_interval{tag}"] = np.where(np.isin(np.arange(len(k)), allowed),
                         ((p[:,low]<=m)&(m<=p[:,high])).astype(float), np.nan)
            for start in range(0,len(allowed),512):
                j = allowed[start:start+512]
                x = edges[j]
                values["reference_center_PIT"][j] = histogram_cdf(x, mass[j], m[j])
                low, high = (x[:, :-1]-m[j,None])/sigma[j,None], (x[:,1:]-m[j,None])/sigma[j,None]
                a = np.where(low>0,log_ndtr(-low),log_ndtr(high))
                b = np.where(low>0,log_ndtr(-high),log_ndtr(low))
                with np.errstate(divide="ignore",invalid="ignore"):
                    terms = a + np.log(-np.expm1(np.minimum(b-a,0)))
                    values["reference_convolved_log_score"][j] = logsumexp(np.log(mass[j]/np.diff(x,axis=1))+terms, axis=1)
            if name == "gaia" and scale == "published":
                values["signed_parallax_predictive_PIT"] = z["gaia_parallax_pit"]
                values["signed_parallax_predictive_log_score"] = z["gaia_parallax_log_score"]
            for tag, v in values.items():
                for lo, hi in zip(R[:-1], R[1:]):
                    o = (r>=lo)&(r<hi)&np.isfinite(v)
                    if not o.any():
                        continue
                    blocks, inv, draws = block_draws(t["sky_block"][k[o]])
                    vj, w = v[o], base[o]
                    for design, weight in (("roster_equal",np.ones(len(w))),("reference_ipw",w)):
                        den = np.bincount(inv,weights=weight)
                        n = np.bincount(inv,weights=weight*vj)
                        ci = interval((draws@n)/(draws@den)) if len(blocks)>1 else [np.nan,np.nan]
                        q16, med, q84 = quantile(vj,weight,[.16,.5,.84])
                        is_pit = tag.endswith("PIT")
                        tail = (vj<.025)|(vj>.975)
                        outputs.append(dict(reference=name, scale=scale, design=design, metric=tag, r_lo=lo,r_hi=hi,
                             n=len(w), ess=ess(weight), blocks=len(blocks), estimated_supported_reference=w.sum(),
                             mean=np.average(vj, weights=weight), mean_lower95=ci[0],mean_upper95=ci[1],
                             q16=q16, median=med,q84=q84, outside_95=np.average(tail, weights=weight) if is_pit else np.nan))
                        if is_pit:
                            for i, x in enumerate(np.histogram(vj,bins=np.linspace(0,1,11),weights=weight)[0]):
                                pit_hist.append(dict(reference=name,scale=scale,design=design,metric=tag,r_lo=lo,r_hi=hi,
                                                     edge_lo=i/10,edge_hi=(i+1)/10,weight=x,n=len(w),ess=ess(weight)))
    return outputs, pit_hist


def faint_parallax(t, z):
    """Fixed displacement of cached PDFs, and power conditional on these PDFs/errors."""
    k = z["supported_rows"]
    p = t["gaia_parallax_corrected"][k]
    err = t["gaia_parallax_error"][k]
    m0 = t["common_observed_r"][k]
    sys = C["gaia"]["geometry_systematic_mas"]
    shifts = np.array(CFG["faint_common_mu_shifts"])
    report = []
    for lo in (20,21,22):
        good = np.flatnonzero((m0>=lo)&(m0<lo+1)&t["gaia_signed_quality"][k]&np.isfinite(p)&(err>0))
        ids = k[good]
        mass, edges = z["qrf_mass"][good], z["qrf_mu_edges"][good]
        q, e, w = p[good], err[good], 1/t["probability"][ids]
        tile, inv, draws = block_draws(t["sky_block"][ids])
        center = (edges[:, :-1]+edges[:,1:])/2
        # Exact bin draws and one shared astrometric zero point per sky block.
        rng = np.random.default_rng(CFG["bootstrap_seed"] + lo)
        u = rng.random((512,len(q)))
        cdf = np.cumsum(mass,axis=1)
        bin_index = np.stack([np.searchsorted(cdf[i], u[:,i]).clip(0,mass.shape[1]-1) for i in range(len(q))],axis=1)
        mu = edges[np.arange(len(q)),bin_index]+rng.random(u.shape)*np.diff(edges)[np.arange(len(q)),bin_index]
        plx = 10**((10.-mu)/5)
        expected = np.sum(mass*10**((10.-center)/5),axis=1)
        noise = rng.normal(size=u.shape)*e + rng.normal(0,sys,size=(len(u),len(tile)))[:,inv]
        observed_scalar = np.average(q-expected, weights=w)
        null = np.average(plx+noise-expected,axis=1,weights=w)
        null_lo,null_hi = np.quantile(null,[.025,.975])
        predictions = [
            [histogram_parallax(ed+shift,ma,y,np.hypot(s,sys)) for ed,ma,y,s in zip(edges,mass,q,e)]
            for shift in shifts
        ]
        baseline = np.array([v["log_score"] for v in predictions[np.flatnonzero(shifts==0)[0]]])
        for shift, vals in zip(shifts,predictions):
            pit = np.array([v["pit"] for v in vals])
            score = np.array([v["log_score"] for v in vals])
            scale = 10**(-shift/5)
            synthetic = np.average(plx*scale+noise-expected,axis=1,weights=w)
            score_block = np.bincount(inv,weights=w*score)
            denom = np.bincount(inv,weights=w)
            ci = interval((draws@score_block)/(draws@denom)) if len(tile)>1 else [np.nan,np.nan]
            diff = score-baseline
            paired_ci = interval((draws @ np.bincount(inv, weights=w*diff))/(draws@denom)) if len(tile)>1 else [np.nan,np.nan]
            report.append(dict(r_lower=lo,r_upper=lo+1,shift_mu=shift,n=len(ids),ess=ess(w),blocks=len(tile),
                 count_negative=int((q<0).sum()),roster_tail_n=int(((pit<.025)|(pit>.975)).sum()),
                 ipw_pit_tail=np.average((pit<.025)|(pit>.975),weights=w),ipw_log_score=np.average(score,weights=w),
                 score_lower95=ci[0],score_upper95=ci[1],observed_mean_residual_mas=observed_scalar,
                 mean_score_change_vs_nominal=np.average(diff,weights=w),score_change_lower95=paired_ci[0],
                 score_change_upper95=paired_ci[1],median_formal_sigma_mas=np.median(e),
                 median_nominal_predictive_parallax_mas=np.median(expected),
                 null_accept_lo_mas=null_lo,null_accept_hi_mas=null_hi,
                 simulated_null_rejection=np.mean((synthetic<null_lo)|(synthetic>null_hi))))
    return report


def run(acquire_only=False, power_only=False):
    DEST.mkdir(parents=True, exist_ok=True)
    if acquire_only:
        t = read(FROZEN/"validation/final_roster.npz",("identity",))
        bibliographic_bj(t)
        return
    if power_only:
        keys=("supported_rows","qrf_mass","qrf_mu_edges")
        marker=DEST/"complete.json"
        note=json.loads(marker.read_text())
        t,z=validation(keys)
        csv_rows(DEST/"faint_parallax_power.csv",faint_parallax(t,z))
        finish("references",note["inputs"],note["notes"])
        return
    t, z = validation()
    b, marker = bibliographic_bj(t)
    assert z["qrf"].shape == b.shape
    scale_path = FROZEN/"training/scales.json"
    scales = json.loads(scale_path.read_text())["offset_mu"]
    pred = {k:z[k] for k in ("qrf","simple","historical")}
    pred["bj"] = b
    summary, paired = compare(t, pred, scales)
    csv_rows(DEST/"weighted_distances.csv",summary)
    csv_rows(DEST/"paired_block_intervals.csv",paired)
    pre, pit = reference_pdf(t,z,scales)
    csv_rows(DEST/"probability_validation.csv",pre)
    csv_rows(DEST/"pit_histograms.csv",pit)
    csv_rows(DEST/"faint_parallax_power.csv",faint_parallax(t,z))
    atomic_npz(DEST/"matched_figure_inputs.npz", **{k:t[k] for k in
               ("north","common_observed_r","common_mag0","class_label","feh","sky_block","probability",*QUALIFIED.values(),
                *(f"{name}_mu" for name in QUALIFIED))}, **pred)
    finish("references", {"validation":sha(FROZEN/"validation/complete.json"),"reference_scale":sha(scale_path),"BJ_query":sha(marker)},
           ["Reference IPW recovers the qualified reference frame. Roster equal weight is retained.",
            "BJ reports its public 16/50/84 quantiles; 95% quantities are unavailable.",
            "Power uses the observed-error design and a shared tile zero point, conditional on the cached PDFs."])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--acquire-only", action="store_true")
    p.add_argument("--power-only", action="store_true")
    args=p.parse_args()
    if not args.acquire_only:
        require_compute()
    run(args.acquire_only,args.power_only)
