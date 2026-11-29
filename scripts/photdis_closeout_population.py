"""Replay the fixed LF scenarios on held-out cached sources and both conditionals."""

import json

import numpy as np
from scipy.special import ndtr

from final_catalogue_population import LABELS, SCENARIOS
from photdis.stage1 import require_compute
from unified_sample_population import GROUPS, MIGRATE, matrix_statistics, phase_group, sample_counts, scenario_tilt
from unified_sample_production import DISTANCE_EDGES, MU_CUTS
from photdis_closeout_common import (FROZEN, RESULT, atomic_npz, block_draws, csv_rows, ess, finish,
                                    interval, read, sha, validation, verified_input)

DEST = RESULT / "population"


def proportions(numerator, denominator):
    return np.divide(numerator, denominator, out=np.full_like(numerator, np.nan), where=denominator > 0)


def selected_responses(matrix):
    # matrix[..., population, reference layer, predicted layer]
    for group, label in enumerate(GROUPS):
        yield f"{label}_reference_5_10_to_predicted_below_2", matrix[..., group, 4, :3].sum(axis=-1), matrix[..., group, 4, :].sum(axis=-1)
    prediction = matrix[..., :, :, 4]
    d = prediction.sum(axis=(-2, -1))
    yield "predicted_5_10_from_reference_below_5", prediction[..., :4].sum(axis=(-2, -1)), d
    yield "predicted_5_10_from_reference_5_10", prediction[..., 4].sum(axis=-1), d
    yield "predicted_5_10_from_reference_above_10", prediction[..., 5:].sum(axis=(-2, -1)), d
    for i, k in enumerate(GROUPS):
        yield f"predicted_5_10_from_{k}", prediction[..., i, :].sum(axis=-1), d


def run():
    DEST.mkdir(parents=True, exist_ok=True)
    t, z = validation(("TYPE", "ls_id", "qrf", "supported_rows", "qrf_pdf_shells"))
    prev = FROZEN / "population/migration.npz"
    N, _ = sample_counts(prev)
    archived = read(prev)
    assert N.sum() == 293399980
    base = 1 / t["probability"]
    group = phase_group(t)
    pred_hard = np.full(len(base), MIGRATE - 1, dtype=int)
    pred_soft = np.eye(MIGRATE)[pred_hard]
    pdf = z["supported_rows"]
    pred_hard[pdf] = np.searchsorted(MU_CUTS, z["qrf"][pdf, 2], side="right") - 1
    pred_soft[pdf, :-1] = z["qrf_pdf_shells"]
    pred_soft[pdf, -1] = 0
    np.testing.assert_allclose(pred_soft.sum(axis=1), 1., atol=2e-6)
    results = dict(layers=DISTANCE_EDGES, population=np.array(GROUPS), definitions=archived["definitions"])
    summary, weights_table, luminosity, ref_layer_support = [], [], [], []
    mr_edges = np.arange(-8, 19, .5)
    for ref in ("specdis", "spdist"):
        zmu, sig = t[f"{ref}_mu"], t[f"{ref}_sigma_mu"]
        good = t[f"{ref}_qualified"] & np.isfinite(zmu) & (sig > 0)
        mu, error = zmu[good], sig[good]
        d, g, w = 10 ** ((mu - 10) / 5), group[good], base[good]
        hard = np.searchsorted(MU_CUTS, mu, side="right") - 1
        soft = np.diff(ndtr((MU_CUTS[None, :] - mu[:, None]) / error[:, None]), axis=1)
        categorical = np.where(g == 3, LABELS.index("giant"), -1)
        args = dict(RA=t["RA"][good], DEC=t["DEC"][good], r0=t["common_mag0"][good, 1],
                    rvs_feh=t["feh"][good], rvs_feh_err=t["feh_error"][good])
        mr = args["r0"] - mu
        labels, inv, draws = block_draws(t["sky_block"][good])
        for scenario in SCENARIOS:
            name = f"{ref}_{scenario}"
            tilt, repairs = scenario_tilt(args, d, categorical, scenario)
            weight = w * tilt
            weight *= w.sum() / weight.sum()
            matrices = np.stack([
                matrix_statistics(hard[j], soft[j], pred_hard[good][j], pred_soft[good][j], weight[j], g[j])
                for j in (inv == block for block in range(len(labels)))
            ])
            matrix = matrices.sum(axis=0)
            np.testing.assert_allclose(matrix, archived[name], rtol=3e-13, atol=1e-9)
            forward = proportions(matrix, matrix.sum(axis=-1, keepdims=True))
            reverse = proportions(matrix, matrix.sum(axis=(-3, -2), keepdims=True))
            results[name] = matrix
            results[f"{name}_forward"] = forward
            results[f"{name}_reverse"] = reverse
            results[f"{name}_blocks"] = matrices
            results[f"{ref}_sky_blocks"] = labels
            key_real = dict((tag, (num, den)) for tag, num, den in selected_responses(matrix))
            for tag, num, den in selected_responses(matrices):
                vals = proportions(draws @ num, draws @ den)
                for method, definition in enumerate(archived["definitions"]):
                    p, q = key_real[tag]
                    lo, hi = interval(vals[:, method])
                    summary.append(dict(reference=ref, scenario=scenario, definition=definition, response=tag,
                                        estimate=float(p[method]/q[method]) if q[method] else np.nan, lower95=lo, upper95=hi,
                                        numerator=p[method], denominator=q[method],
                                        occupied_blocks=int(np.count_nonzero(den[:, method]))))
            for phase, key in enumerate(GROUPS):
                use = g == phase
                sample = weight[use]
                clip_lo, clip_hi = np.isclose(tilt[use], .02), np.isclose(tilt[use], 40.)
                weights_table.append(dict(reference=ref, scenario=scenario, population=key, n=int(use.sum()),
                                          ess=ess(sample), blocks=len(np.unique(inv[use])), weight=sample.sum(),
                                          lower_clipped=int(clip_lo.sum()), upper_clipped=int(clip_hi.sum()),
                                          lower_clipped_weight=sample[clip_lo].sum(), upper_clipped_weight=sample[clip_hi].sum(),
                                          magnitude_outside_hist_weight=sample[(mr[use]<mr_edges[0])|(mr[use]>=mr_edges[-1])].sum(),
                                          stable_underflow_replays=repairs))
                for lab, probability in (("hard", np.eye(len(DISTANCE_EDGES)-1)[hard[use]]),
                                         ("Gaussian integrated", soft[use])):
                    for k in range(probability.shape[1]):
                        mass = probability[:,k]
                        q = sample * mass
                        ref_layer_support.append(dict(reference=ref,scenario=scenario,population=key,reference_assignment=lab,
                            reference_lo=DISTANCE_EDGES[k],reference_hi=DISTANCE_EDGES[k+1],
                            n_hard=int(np.count_nonzero(hard[use]==k)),n_at_least_one_percent=int(np.count_nonzero(mass>=.01)),
                            ess=ess(q),weight=q.sum(),blocks_at_least_one_percent=len(np.unique(inv[use][mass>=.01]))))
                by_block = np.zeros((len(labels), len(mr_edges) - 1))
                for block in np.unique(inv[use]):
                    source = use & (inv == block)
                    by_block[block] = np.histogram(mr[source], bins=mr_edges, weights=weight[source])[0]
                boot = proportions(draws @ by_block, (draws @ by_block).sum(axis=1, keepdims=True))
                h = by_block.sum(axis=0)
                for k, (lo, hi) in enumerate(zip(mr_edges[:-1], mr_edges[1:])):
                    low, high = interval(boot[:, k])
                    luminosity.append(dict(reference=ref, scenario=scenario, population=key, mr_low=lo, mr_high=hi,
                                           weight=h[k], fraction=h[k]/h.sum() if h.sum() else np.nan, lower95=low, upper95=high))
    atomic_npz(DEST / "migration_conditionals.npz", **results)
    csv_rows(DEST / "responses.csv", summary)
    csv_rows(DEST / "weights_and_clipping.csv", weights_table)
    csv_rows(DEST / "weighted_luminosity.csv", luminosity)
    csv_rows(DEST / "reference_layer_support.csv", ref_layer_support)
    finish("population", {"validation": sha(FROZEN/"validation/complete.json"), "frozen_migration": sha(prev)},
           ["The four original aggregate matrices for both reference channels and all three fixed scenarios were replayed.",
            "Forward sums over predicted layer including No PDF. Reverse sums over class and reference layers.",
            "Each 95% interval resamples final reference sky blocks; scenario variation is separate."])


if __name__ == "__main__":
    require_compute()
    run()
