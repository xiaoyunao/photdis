#!/usr/bin/env python3
"""Recover released VAC Gaia keys when a usable spectral coordinate is absent."""

import json
from pathlib import Path

import numpy as np

from photdis.gaia import SOURCE_ID_HEALPIX_FACTOR
from photdis.reference_v1_4 import unique_join
from photdis.stage1 import require_compute
from unified_sample_references import CHANNELS, DEST, columns, verified_input
from v2_0_common import atomic_npz, save_json, sha


def run():
    source_receipt, match_receipt, gaia_receipt = (DEST / name for name in
                                                 ('spectra_sources.json', 'spectra_matches.json', 'gaia_sources.json'))
    source = json.loads(source_receipt.read_text())['outputs']
    matched = json.loads(match_receipt.read_text())['outputs']
    tiles = {r['pixel']: r for r in json.loads(gaia_receipt.read_text())['tiles']}
    outputs = {}
    for name in CHANNELS[1:]:
        path = DEST / f'{name}_source_index.npz'
        spec = columns(verified_input(path, source_receipt, source[path.name]), ('source_id', 'valid_position', 'qualified'))
        f = DEST / f'{name}_all_matches.npz'
        optical = columns(verified_input(f, match_receipt, matched[f.name]), ('ls_id', 'row', 'accepted'))
        used = optical['accepted']
        already = optical['ls_id'][used]
        candidate = np.flatnonzero(~spec['valid_position'] & (spec['source_id'] > 0))
        n_candidate = len(candidate)
        key = spec['source_id'][candidate]
        unique = unique_join(key, spec['source_id']) >= 0
        candidate, key = candidate[unique], key[unique]
        pixel = key // SOURCE_ID_HEALPIX_FACTOR
        order = np.argsort(pixel)
        blocks = np.r_[0, np.flatnonzero(np.diff(pixel[order])) + 1, len(order)]
        rows, sources = [], []
        for lo, hi in zip(blocks[:-1], blocks[1:]):
            if lo == hi:
                continue
            j = order[lo:hi]
            n = int(pixel[j[0]])
            bound = tiles.get(n)
            if not bound or not bound['matches']:
                continue
            a = DEST / 'gaia_tiles' / f'{n:05d}.npz'
            g = columns(verified_input(a, gaia_receipt, bound['sha256']), ('ls_id', 'source_id', 'TYPE', 'position_ok'))
            k = unique_join(key[j], g['source_id'])
            ok = np.flatnonzero(k >= 0)
            okay = ok[g['position_ok'][k[ok]] & (g['TYPE'][k[ok]] == b'PSF')]
            rows.append(candidate[j[okay]])
            sources.append(g['ls_id'][k[okay]])
        row = np.concatenate(rows) if rows else np.empty(0, 'i8')
        ids = np.concatenate(sources) if sources else np.empty(0, 'i8')
        take = ~np.isin(ids, already) & ~np.isin(row, optical['row'][used])
        row, ids = row[take], ids[take]
        if len(ids) != len(np.unique(ids)) or len(row) != len(np.unique(row)):
            raise ValueError('Positionless Gaia route is not one-to-one')
        p = DEST / f'{name}_gaia_key_only.npz'
        atomic_npz(p, ls_id=ids, row=row, TYPE=np.full(len(ids), 'PSF', 'S3'))
        outputs[name] = dict(sha256=sha(p), positionless_with_key=n_candidate,
                             unique_gaia_candidate=len(candidate), admitted=len(ids), qualified=int(spec['qualified'][row].sum()))
    receipt = dict(inputs={p.name: sha(p) for p in (source_receipt, match_receipt, gaia_receipt)}, outputs=outputs,
                   astrometry='verified LS–Gaia positions and published unique reference ID; missing VAC coordinates retained')
    save_json(DEST / 'positionless_gaia.json', receipt)
    print(outputs, flush=True)


if __name__ == '__main__':
    require_compute()
    run()
