"""Recompute reference-conditioned migration on the frozen common distance scale."""
import json

import numpy as np
from scipy.special import ndtr

from final_catalogue_population import LABELS, SCENARIOS
from photdis.stage1 import require_compute
from photdis_closeout_common import FROZEN, atomic_npz, block_draws, csv_rows, ess, interval, read, sha, validation, verified_input
from photdis_closeout_population import proportions, selected_responses
from unified_sample_population import GROUPS, MIGRATE, matrix_statistics, phase_group, scenario_tilt
from unified_sample_production import DISTANCE_EDGES, MU_CUTS
from v2_0_common import save_json

DEST = FROZEN.parent / "photdis_final_v2/population"
REFERENCES = ("specdis", "spdist")


def paired_offsets(freeze):
    training = FROZEN / "training"
    receipt = json.loads((training / "complete.json").read_text())
    registry = json.loads(verified_input(training / "registry.json", training / "complete.json",
                                        receipt["registration_sha256"]).read_text())
    data = {name: [] for name in REFERENCES}
    for part in registry:
        t = read(verified_input(part["path"], training / "registry.json", part["sha256"]),
                 ("TYPE", "reference_role", "gaia_geometry_quality", "gaia_mu", "sky_block",
                  "specdis_mu", "spdist_mu", "specdis_qualified", "spdist_qualified"))
        assert np.all(t["TYPE"] == b"PSF")
        anchor = (t["reference_role"] == 0) & t["gaia_geometry_quality"]
        for name in REFERENCES:
            j = anchor & t[f"{name}_qualified"]
            data[name].append(np.column_stack((t["sky_block"][j], t["gaia_mu"][j] - t[f"{name}_mu"][j])))
    data = {k: np.concatenate(v) for k, v in data.items()}
    blocks = np.unique(np.concatenate([v[:, 0] for v in data.values()]))
    draws = np.random.default_rng(20261129).multinomial(len(blocks), np.full(len(blocks), 1 / len(blocks)), 384)
    out = []
    for definition, name in zip(freeze["anchors"], REFERENCES):
        b, r = data[name].T
        assert len(b) == definition["matched_geometry"] and len(np.unique(b)) == definition["geographic_blocks"]
        np.testing.assert_equal(np.median(r), freeze["offset_mu"][name])
        order = np.argsort(r, kind="stable")
        multiplicity = draws[:, np.searchsorted(blocks, b[order])]
        cum = multiplicity.cumsum(axis=1)
        n = cum[:, -1]
        assert np.all(n > 0)
        i = np.arange(len(draws))
        lo = np.argmax(cum > ((n - 1) // 2)[:, None], axis=1)
        hi = np.argmax(cum > (n // 2)[:, None], axis=1)
        out.append((r[order[lo]] + r[order[hi]]) / 2)
    offsets = np.column_stack(out)
    atomic_npz(DEST / "calibration_draws.npz", names=np.array(REFERENCES), blocks=blocks,
               multiplicities=draws, additive_mu=offsets, covariance=np.cov(offsets.T))
    return offsets


def rows(selection, group, reference, sigma, predicted, pdf, base, args, population, scenario, offset):
    mu = reference + offset
    d = 10 ** ((mu - 10) / 5)
    mr = args["r0"] - mu
    tilt, stable = scenario_tilt(args, d, population, scenario)
    w = base * tilt
    w *= base.sum() / w.sum()
    hard = np.searchsorted(MU_CUTS, mu, side="right") - 1
    soft = np.diff(ndtr((MU_CUTS[None, :] - mu[:, None]) / sigma[:, None]), axis=1)
    mats = np.stack([matrix_statistics(hard[j], soft[j], predicted[j], pdf[j], w[j], group[j]) for j in selection])
    return mu, d, mr, w, tilt, stable, hard, soft, mats


def responses(matrices, draws):
    total = matrices.sum(axis=0)
    fixed = {tag: (n, d) for tag, n, d in selected_responses(total)}
    return {tag: (proportions(*fixed[tag]), proportions(draws @ n, draws @ d), fixed[tag], (d > 0).sum(axis=0))
            for tag, n, d in selected_responses(matrices)}


def run():
    DEST.mkdir(parents=True, exist_ok=True)
    scales = FROZEN / "training/scales.json"
    freeze = json.loads(scales.read_text())
    calibration = paired_offsets(freeze)
    t, z = validation(("TYPE", "ls_id", "qrf", "supported_rows", "qrf_pdf_shells"))
    previous = FROZEN / "population/migration.npz"
    archive = read(previous)
    assert archive["target_support"].sum() == 293399980
    group = phase_group(t)
    hard = np.full(len(group), MIGRATE - 1, dtype=int)
    pred = np.eye(MIGRATE)[hard]
    ipdf = z["supported_rows"]
    hard[ipdf] = np.searchsorted(MU_CUTS, z["qrf"][ipdf, 2], side="right") - 1
    pred[ipdf, :-1], pred[ipdf, -1] = z["qrf_pdf_shells"], 0.
    np.testing.assert_allclose(pred.sum(axis=1), 1., atol=2e-6)
    result = {k: archive[k] for k in ("layers", "population", "definitions")}
    ledger, support, lf, boundary, sensitivity = [], [], [], [], []
    mr_edges = np.arange(-8., 19.5, .5)
    for k, name in enumerate(REFERENCES):
        mu, sigma = t[f"{name}_mu"], t[f"{name}_sigma_mu"]
        keep = t[f"{name}_qualified"] & np.isfinite(mu) & (sigma > 0)
        block, inverse, draws = block_draws(t["sky_block"][keep])
        selection = [inverse == q for q in range(len(block))]
        g, mu, sigma, pdf, phard = group[keep], mu[keep], sigma[keep], pred[keep], hard[keep]
        base = 1 / t["probability"][keep]
        args = {label: t[key][keep] for label, key in (("RA", "RA"), ("DEC", "DEC"), ("rvs_feh", "feh"), ("rvs_feh_err", "feh_error"))}
        args["r0"] = t["common_mag0"][keep, 1]
        pop = np.where(g == 3, LABELS.index("giant"), -1)
        offset = freeze["offset_mu"][name]
        result[f"{name}_sky_blocks"] = block
        for scenario in SCENARIOS:
            run_args = selection, g, mu, sigma, phard, pdf, base, args, pop, scenario
            common, d, mr, w, tilt, stable, rh, rs, matrices = rows(*run_args, offset)
            _, _, _, old_weights, _, _, _, _, old = rows(*run_args, 0.)
            key = f"{name}_{scenario}"
            matrix = matrices.sum(axis=0)
            np.testing.assert_allclose(old.sum(axis=0), archive[key], rtol=5e-12, atol=1e-8)
            result[key], result[key + "_blocks"] = matrix, matrices
            result[key + "_forward"] = proportions(matrix, matrix.sum(axis=-1, keepdims=True))
            result[key + "_reverse"] = proportions(matrix, matrix.sum(axis=(-3, -2), keepdims=True))
            np.testing.assert_allclose(matrix[..., -1].sum(axis=(-2, -1)), np.repeat(w[phard == MIGRATE - 1].sum(), 4), rtol=1e-6)
            for suffix, axes in (("_forward", -1), ("_reverse", (-3, -2))):
                q = np.nansum(result[key + suffix], axis=axes)
                np.testing.assert_allclose(q[q > 0], 1.)
            legacy = responses(old, draws)
            for tag, (point, boot, pair, occupied) in responses(matrices, draws).items():
                oldpoint, oldboot = legacy[tag][:2]
                for method, definition in enumerate(archive["definitions"]):
                    low, high = interval(boot[:, method])
                    dlow, dhigh = interval(boot[:, method] - oldboot[:, method])
                    ledger.append(dict(reference=name, scenario=scenario, definition=definition, response=tag,
                        estimate=point[method], lower95=low, upper95=high, published=oldpoint[method],
                        change=point[method]-oldpoint[method], change_lower95=dlow, change_upper95=dhigh,
                        numerator=pair[0][method], denominator=pair[1][method], occupied_blocks=occupied[method]))
            anchor = freeze["anchors"][k]
            # Offset-only propagation uses every shared channel draw, independently of the final-roster sampling interval.
            scale_draws = np.r_[anchor["q16"], anchor["q84"], calibration[:, k]]
            scale_stats = {}
            boundaries = 10 + 5 * np.log10([2, 5, 10])
            for delta in scale_draws:
                pert = mu + delta
                dw, _ = scenario_tilt(args, 10**((pert - 10)/5), pop, scenario)
                dw *= base
                dw *= base.sum()/dw.sum()
                gi = g == 3
                c = ndtr((boundaries[None, :] - pert[:, None]) / sigma[:, None])
                f = dw * pdf[:, 4]
                gden = dw[gi] @ (c[gi, 2] - c[gi, 1])
                val = np.array([((dw * pdf[:, :3].sum(axis=1))[gi] @ (c[gi, 2] - c[gi, 1])) / gden,
                    f @ c[:, 1] / f.sum(), f @ (c[:, 2] - c[:, 1]) / f.sum(), f @ (1 - c[:, 2]) / f.sum()])
                for j, v in enumerate(val):
                    scale_stats.setdefault(j, []).append(v)
            tags = ("giant_reference_5_10_to_predicted_below_2", "predicted_5_10_from_reference_below_5",
                    "predicted_5_10_from_reference_5_10", "predicted_5_10_from_reference_above_10")
            result[key + "_offset_only_responses"] = np.asarray([scale_stats[j][2:] for j in range(len(tags))])
            for j, tag in enumerate(tags):
                q = scale_stats[j]
                lo, hi = interval(q[2:])
                sensitivity.append(dict(reference=name, scenario=scenario, response=tag, at_saved_q16=q[0],
                    at_saved_q84=q[1], offset_only_lower95=lo, offset_only_upper95=hi))
            for limit, edge in zip((2, 5, 10), boundaries):
                for which, trial in (("published", mu), ("common", common)):
                    close = np.abs(trial - edge) <= .15
                    weights = old_weights if which == "published" else w
                    p = ndtr((edge - trial) / sigma)
                    boundary.append(dict(reference=name, scenario=scenario, scale=which, boundary_kpc=limit,
                        close_n=int(close.sum()), close_weight=weights[close].sum(), hard_below=weights[trial<edge].sum(),
                        soft_below=weights@p, soft_below_close=weights[close]@p[close]))
            for j, label in enumerate(GROUPS):
                take = g == j
                weights = w[take]
                low_clip = np.isclose(tilt[take], .02)
                high_clip = np.isclose(tilt[take], 40.)
                for kind, rp in (("hard", np.eye(rs.shape[1])[rh]), ("integrated", rs)):
                    for layer, (left, right) in enumerate(zip(DISTANCE_EDGES[:-1], DISTANCE_EDGES[1:])):
                        mass = rp[take, layer]
                        support.append(dict(reference=name, scenario=scenario, population=label, assignment=kind,
                            lo=left, hi=right, n=int((rh[take]==layer).sum()), ess=ess(weights*mass),
                            blocks=len(np.unique(inverse[take][mass>=.01])), n_at_least_one_percent=int((mass>=.01).sum()),
                            weight=weights@mass, lower_clipped=int(low_clip.sum()), upper_clipped=int(high_clip.sum()),
                            lower_clipped_weight=weights[low_clip].sum(), upper_clipped_weight=weights[high_clip].sum(),
                            population_weight=weights.sum(), stable_replays=stable))
                h = np.stack([np.histogram(mr[take&jblock], mr_edges, weights=w[take&jblock])[0] for jblock in selection])
                sampled = draws @ h
                all_w = np.array([w[take&jblock].sum() for jblock in selection])
                normalized = proportions(sampled, (draws@all_w)[:, None])
                for i, (left, right) in enumerate(zip(mr_edges[:-1], mr_edges[1:])):
                    lo, hi = interval(normalized[:, i])
                    lf.append(dict(reference=name, scenario=scenario, population=label, mr_low=left, mr_high=right,
                        weight=h[:,i].sum(), fraction=h[:,i].sum()/weights.sum() if len(weights) else np.nan,
                        lower95=lo, upper95=hi, ess=ess(weights), occupied_blocks=len(np.unique(inverse[take])),
                        overflow_weight=weights.sum()-h.sum(), population_weight=weights.sum()))
            mix = w * pdf[:, 4]
            domain = [.2, 100.]
            for _ in range(12):
                ends = ndtr((10+5*np.log10(domain)[None, :] - common[:,None]) / sigma[:,None])
                tails = mix @ np.column_stack((ends[:,0], 1-ends[:,1])) / mix.sum()
                if np.max(tails) < .001:
                    break
                if tails[0] >= .001:
                    domain[0] /= 2
                if tails[1] >= .001:
                    domain[1] *= 2
            assert np.max(tails) < .001
            grid = np.unique(np.r_[np.geomspace(*domain, 400), 5., 10.])
            hg = 10+5*np.log10(grid)
            cdf = np.stack([mix[j] @ ndtr((hg[None,:] - common[j,None])/sigma[j,None]) for j in selection])
            total = np.array([mix[j].sum() for j in selection])
            center = cdf.sum(axis=0)/total.sum()
            draws_cdf = proportions(draws@cdf, (draws@total)[:,None])
            reverse = result[key+"_reverse"][3, :, :, 4].sum(axis=0)
            np.testing.assert_allclose(center[np.searchsorted(grid,[5.,10.])], [reverse[:4].sum(),reverse[:5].sum()], atol=2e-7)
            result[key+"_distance_cdf"] = np.column_stack((grid, center, np.quantile(draws_cdf,.025,axis=0), np.quantile(draws_cdf,.975,axis=0)))
            print(key, flush=True)
    atomic_npz(DEST / "migration_conditionals.npz", **result)
    for name, data in (("responses",ledger),("reference_layer_support",support),("weighted_luminosity",lf),
                       ("boundary_sensitivity",boundary),("shared_offset_sensitivity",sensitivity)):
        csv_rows(DEST / f"{name}.csv", data)
    save_json(DEST / "complete.json", dict(frozen={p: sha(FROZEN / p) for p in ("sample/complete.json", "model/freeze.json",
        "delivery/complete.json", "validation/complete.json", "training/scales.json", "population/migration.npz")},
        outputs={p.name: sha(p) for p in sorted(DEST.iterdir()) if p.name != "complete.json"}))


if __name__ == "__main__":
    require_compute()
    run()
