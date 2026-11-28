#!/usr/bin/env python3
"""Compare the frozen common QRF with HSC multicolour estimates on identical S rows."""

import argparse
import json

import joblib
import numpy as np

from photdis.stage1 import require_compute
from photdis.v3.metrics import distance_summary
from unified_sample_catalogue import R_CELLS
from unified_sample_deep import DEST, SURVEY_FIELDS
from unified_sample_model import DEST as MODEL, model_inputs, predict_batches
from unified_sample_references import columns, verified_input
from unified_sample_training_pool import index
from v2_0_common import atomic_npz, csv_rows, save_json, sha


def run(field, workers):
    p = DEST / field
    source = p / 'matched.npz'
    core = columns(source, ('ls_id', 'TYPE', 'source_id', 'flux', 'flux_ivar', 'mw_transmission', 'north', 'common_observed_r'))
    a = p / 'external_multicolour.npz'
    receipt = p / 'external_multicolour.json'
    external = columns(verified_input(a, receipt, json.loads(receipt.read_text())['model_pdf_summary_sha256']),
                       ('ls_id', 'TYPE', 'support', 'mu_quantiles', 'anchor'))
    order = np.argsort(core['ls_id'])
    j = index(core['ls_id'][order], external['ls_id'])
    if (j < 0).any() or not np.all((core['TYPE'][order[j]] == b'PSF') & (external['TYPE'] == b'PSF')):
        raise ValueError('External estimates are not registered to the same typed S sources')
    good = external['support'] & ~external['anchor']
    i = order[j[good]]
    pht = {k: v[i] for k, v in core.items()}
    pht['identity'] = np.where(pht['source_id'] > 0, pht['source_id'], -pht['ls_id'])
    freeze = MODEL / 'freeze.json'
    m = json.loads(freeze.read_text())
    model = joblib.load(verified_input(MODEL / f"{m['selected']}.joblib", freeze, m['adopted_model_sha256']))
    transform, _ = model_inputs()
    if np.intersect1d(model.training_identity, pht['identity']).size:
        raise ValueError('The held-out deep-field roster overlaps the common fit')
    predicted = predict_batches(model, pht, transform, workers)
    q = np.full((len(external['ls_id']), 5), np.nan)
    q[np.flatnonzero(good)[predicted['index']]] = predicted['mu']
    r = core['common_observed_r'][order[j]]
    rows = []
    for lo, hi in zip(R_CELLS[:-1], R_CELLS[1:]):
        chosen = good & (r >= lo) & (r < hi)
        rows.append(dict(field=field, lower=lo, upper=hi, hsc_support=int(chosen.sum()), **distance_summary(q[chosen], external['mu_quantiles'][chosen,2])))
    output = p / 'photdis_comparison.npz'
    atomic_npz(output, ls_id=external['ls_id'], TYPE=external['TYPE'], external_mu=external['mu_quantiles'], qrf_mu=q,
               external_comparison_supported=good, r=r)
    csv_rows(p / 'photdis_comparison.csv', rows)
    save_json(p / 'photdis_comparison.json', dict(frozen_common_qrf=sha(freeze), external_distance_source=sha(receipt),
              denominator=int(good.sum()), with_qrf=int(np.isfinite(q[:,2]).sum()), source_matched=sha(source),
              outputs={k.name: sha(k) for k in (output, p / 'photdis_comparison.csv')}))
    print(field, int(good.sum()), int(np.isfinite(q[:,2]).sum()), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('field', choices=SURVEY_FIELDS)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    require_compute()
    run(args.field, args.workers)
