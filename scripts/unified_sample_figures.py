#!/usr/bin/env python3
"""Render the eight common-sample science plates with the frozen v3.8 style."""

import argparse
import csv
import json
from pathlib import Path

import healpy as hp
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import FuncFormatter
import numpy as np

from photdis.stage1 import require_compute
from photdis_figure_style import BLUE, GRAY, GREEN, ORANGE, STYLE
from unified_sample_scan import OUT
from v2_0_common import ROOT, save_json, sha
from v3_8_direct_figures import DIST, RES, XCOL, MABS, density, plt, save
from v3_10_figures import check_templates

F = OUT / 'paper_figures'
T = OUT / 'validation'
CHANNELS = ('gaia', 'specdis', 'spdist')
LABEL = ('Gaia', 'SpecDis', 'SPDist')


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def arrays(path):
    with np.load(path, allow_pickle=False) as x:
        return {key: x[key] for key in x.files}


def structure_arrays():
    production = OUT / 'systems/member_distances.npz'
    return arrays(production if production.is_file() else OUT / 'systems/heldout_forecast/member_distances.npz')


def intervals(rows, name='r_min', maximum='r_max'):
    edges = np.array([(float(r[name]), float(r[maximum])) for r in rows]).reshape(-1, 2)
    edges[~np.isfinite(edges)] = 13.
    return edges.mean(axis=1)


def native_sky():
    scopes = arrays(OUT / 'delivery/catalogue_sky.npz')
    nside = int(scopes['nside'])
    geometry = sum(arrays(OUT / f'area/{s}/area.npz')['deg2'].sum(axis=0) for s in ('north', 'south'))
    area, deep = geometry[1], geometry[-1]
    l = np.linspace(-180, 180, 541)
    b = np.linspace(-90, 90, 271)
    x, y = np.meshgrid((l[:-1] + l[1:]) / 2, (b[:-1] + b[1:]) / 2)
    r, d = hp.Rotator(coord=('G', 'C'))(x.ravel(), y.ravel(), lonlat=True)
    pixel = hp.ang2pix(nside, r, d, lonlat=True, nest=True).reshape(x.shape)
    z = scopes['layer_pdf_mass'].sum(axis=0)
    sample = scopes['states'].sum(axis=(0, 1))
    rows = []
    panels = (('All observed sources', sample), ('Within 2 kpc', z[:3].sum(axis=0)),
              ('2–5 kpc', z[3]), ('5–10 kpc', z[4]))
    fig, axs = plt.subplots(2, 2, subplot_kw={'projection': 'aitoff'}, figsize=(22, 12), layout='constrained')
    output = {}
    for i, (ax, (tag, n)) in enumerate(zip(axs.ravel(), panels)):
        z = np.divide(n, area, out=np.zeros(len(area)), where=area > 0)
        q = z[pixel]
        positive = q[q > 0]
        vmax = max(np.quantile(positive, .98), 2.) if len(positive) else 2.
        lowest = max(1., vmax/1e4)
        img = ax.pcolormesh(np.deg2rad(-l), np.deg2rad(b), np.ma.masked_less_equal(q, 0),
                            cmap='viridis', norm=LogNorm(lowest, vmax), rasterized=True)
        fig.colorbar(img, ax=ax, pad=.02, label='Sources per square degree')
        ax.xaxis.set_major_formatter(FuncFormatter(lambda angle, _: f'{-round(np.rad2deg(angle))}°'))
        ax.set_title(f'{tag} · {n.sum():,.0f}', pad=22)
        if i in (0,):
            ax.set_xlabel('Galactic longitude')
        rows.append(dict(panel=tag, source_equivalents=float(n.sum()), area_deg2=float(area.sum()),
                         all_bands_native_5sigma_23_deg2=float(deep.sum()),
                         source_equivalents_without_area=float(n[area == 0].sum())))
        output[f'count_{i}'] = n
    fig.suptitle('Unified Legacy Surveys DR11 sample and probability-weighted distance layers')
    save(fig, F, 'F01_unified_sky', rows,
         dict(area=area, native_5sigma_23_area=deep, longitude=l, latitude=b, pixel_map=pixel, **output))


def photometric_seam():
    path = OUT / 'calibration/validation/final_photometric_residuals.csv'
    tab = table(path)
    final = table(T / 'independent_distance_seam.csv')
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.5), layout='constrained')
    for axis, name, unit_label in [(ax[0], 'g_minus_r', 'Dereddened g − r (mag)'), (ax[1], 'observed_r', 'Observed r (mag)')]:
        for band, color in zip('GRZ', (BLUE, ORANGE, GREEN)):
            rows = [r for r in tab if r['role'] == 'final' and r['axis'] == name and r['band'] == band
                    and int(r['n']) >= 32 and np.isfinite(float(r['low']) + float(r['high']))]
            x = intervals(rows, 'low', 'high')
            median = np.array([float(r['median']) for r in rows])
            mad = np.array([float(r['nmad']) for r in rows])
            axis.plot(x, median, marker='o', color=color, label=f'{band.lower()}, N={sum(int(r["n"]) for r in rows):,}')
            axis.fill_between(x, median-mad, median+mad, color=color, alpha=.1)
        axis.axhline(0, color=GRAY, lw=1.)
        axis.set(xlabel=unit_label, ylabel='South − transformed north (mag)')
        axis.legend()
    chosen = [r for r in final if int(r['n']) >= 16]
    x = intervals(chosen, 'r_lower', 'r_upper')
    y = [float(r['median_mu_seam']) for r in chosen]
    ax[2].axhspan(-.05, .05, color=GREEN, alpha=.16, label='Median seam target')
    ax[2].plot(x, y, color=BLUE, marker='o', label=f'Final pairs, N={sum(int(r["n"]) for r in chosen):,}')
    ax[2].axhline(0, color=GRAY, lw=1.5)
    ax[2].set(xlabel='Observed r (mag)', ylabel='North − south distance modulus (mag)')
    ax[2].legend()
    fig.suptitle('Same-star passband and distance consistency')
    save(fig, F, 'F02_native_seam', [*tab, *final])


def distances(t, p):
    fig, axs = plt.subplots(2, 3, figsize=(18, 9), sharex='col', layout='constrained')
    rows, compact = [], {}
    q = p['qrf']
    for i, (name, label) in enumerate(zip(CHANNELS, LABEL)):
        flag = 'gaia_geometry_quality' if name == 'gaia' else f'{name}_qualified'
        use = t[flag] & np.isfinite(q).all(axis=1)
        reference = 10**((t[f'{name}_mu'][use]-10)/5)
        output = 10**((q[use, 2]-10)/5)
        diff = q[use, 2] - t[f'{name}_mu'][use]
        a, b = axs[:, i]
        h = density(fig, a, reference, output, DIST, DIST)
        k = density(fig, b, reference, diff, DIST, RES)
        compact.update({name+'_distances': h, name+'_residuals': k})
        a.plot(DIST[[0, -1]], DIST[[0, -1]], ls='--', color=ORANGE)
        b.axhline(0, color=ORANGE, ls='--')
        a.set(xscale='log', yscale='log', title=f'{label} · N = {len(reference):,}')
        b.set(xscale='log', xlabel='Reference distance (kpc)')
        rows.append(dict(reference=label, n=len(reference), outside_distance_axes=len(reference)-h.sum(), outside_residual_axes=len(reference)-k.sum()))
    axs[0, 0].set_ylabel('Photometric median distance (kpc)')
    axs[1, 0].set_ylabel('Distance modulus residual (mag)')
    fig.suptitle('Distances on the same held-out Legacy Surveys point sources')
    save(fig, F, 'F03_same_star_distances', rows, dict(distance_edges=DIST, residual_edges=RES, **compact))


def calibration(t, p):
    fig, axs = plt.subplots(2, 3, figsize=(18, 9), layout='constrained')
    metrics = table(T / 'matched_distance_statistics.csv')
    rows = []
    for col, (name, pretty) in enumerate(zip(CHANNELS, LABEL)):
        ax, bx = axs[:, col]
        for side, tone in (('True', BLUE), ('False', ORANGE)):
            selected = [r for r in metrics if r['reference'] == name and r['method'] == 'qrf' and r['coordinate'] == 'r'
                        and r['cohort'] == 'own_support' and r['north'] == side and int(r['n']) >= 10]
            x = intervals(selected, 'low', 'high')
            q = 100*np.array([float(r['median_relative']) for r in selected])
            y = 100*np.array([float(r['nmad_relative']) for r in selected])
            side_name = 'North' if side == 'True' else 'South'
            ax.plot(x, q, '-o', color=tone, label=f'{side_name}, N={sum(int(r["n"]) for r in selected):,}')
            ax.fill_between(x, q-y, q+y, color=tone, alpha=.13)
            rows.extend(selected)
        ax.axhline(0, color=GRAY, lw=1)
        ax.set(title=pretty, xlabel='Observed r (mag)', ylabel='Relative distance residual (%)', xlim=(14, 23))
        ax.legend()
        z = p[f'{name}_parallax_pit'] if name == 'gaia' else p[f'{name}_reference_pit']
        slices = ((-np.inf, 20, BLUE), (20, 21, ORANGE), (21, 22, GREEN), (22, 23, GRAY))
        for low, high, tone in slices:
            s = t['common_observed_r'][p['supported_rows']]
            binned = z[(s >= low) & (s < high) & np.isfinite(z)]
            hist, x = np.histogram(binned, np.linspace(0, 1, 21))
            label = 'r < 20' if high == 20 else f'{low} ≤ r < {high}'
            if len(binned) >= 12:
                bx.stairs(hist/hist.sum() * 20, x, color=tone, label=f'{label}, N={len(binned):,}')
            elif len(binned):
                bx.plot(binned, np.full(len(binned), .04), linestyle='none', marker='|', markersize=9,
                        transform=bx.get_xaxis_transform(), color=tone, label=f'{label}, N={len(binned):,}')
            rows.extend(dict(reference=name, magnitude=f'{low:g}–{high:g}', pit_low=xl, pit_high=xh, count=int(n))
                        for xl, xh, n in zip(x[:-1], x[1:], hist))
        bx.axhline(1, color=GRAY, ls='--')
        bx.set(xlabel='Signed-parallax PIT' if name == 'gaia' else 'Reference-center PIT', ylabel='Probability density')
        bx.legend()
    fig.suptitle('Magnitude-dependent distance errors and probability calibration')
    save(fig, F, 'F04_error_and_pdf_calibration', rows)


def cluster_sequences():
    t = structure_arrays()
    c = t['common_mag0'][:, 0] - t['common_mag0'][:, 1]
    mr = t['common_mag0'][:, 1] - t['mu']
    residual = t['mu_qrf'][:, 2] - t['mu']
    chosen = ('M13', 'M92', 'NGC_6362')
    fig, axs = plt.subplots(2, 4, figsize=(21, 10), layout='constrained')
    rows = []
    freeze = json.loads((OUT / 'model/freeze.json').read_text())
    train = arrays(OUT / 'training' / f"{freeze['selected']}.npz")
    colour = train['common_mag0'][:, 0] - train['common_mag0'][:, 1]
    for z, side in enumerate((False, True)):
        a = axs[z, 0]
        use = train['north'] == side
        hist = density(fig, a, colour[use], train['common_mag0'][use, 1] - train['label_mu'][use], XCOL, MABS)
        a.set(xlabel='Dereddened g − r (mag)', ylabel='Reference absolute r (mag)', ylim=(11, -2),
              title=f'{"North" if side else "South"} training · N = {use.sum():,}')
        rows.append(dict(system='north_training' if side else 'south_training', observed=int(use.sum()), cmd_histogram=int(hist.sum())))
    for i, name in enumerate(chosen, 1):
        j = t['system'] == name
        ax, bx = axs[:, i]
        h = density(fig, ax, c[j], mr[j], XCOL, MABS)
        ax.set(xlabel='Dereddened g − r (mag)', ylabel='Reference absolute r (mag)', ylim=(11, -2),
               title=f'{name.replace("_", " ")} · N = {j.sum():,}')
        q = j & np.isfinite(residual)
        k = density(fig, bx, t['common_observed_r'][q], residual[q], np.linspace(15, 23, 65), RES)
        bx.axhline(0, color=ORANGE, ls='--')
        bx.set(xlabel='Observed r (mag)', ylabel='Distance modulus residual (mag)', title=f'Finite PDF · N = {q.sum():,}')
        rows.append(dict(system=name, observed=int(j.sum()), forecast=int(q.sum()), cmd_histogram=int(h.sum()), residual_histogram=int(k.sum())))
    fig.suptitle('Distance scale along independent cluster sequences')
    save(fig, F, 'F05_cluster_sequences', rows)


def migration():
    t = arrays(OUT / 'population/migration.npz')
    census = {r['reference']: int(r['measured_valid']) for r in table(OUT / 'population/support.csv')}
    fig, axs = plt.subplots(2, 3, figsize=(18, 10), layout='constrained')
    rows = []
    for a, name in enumerate(('specdis', 'spdist')):
        for b, case in enumerate(('empirical', 'disk_rich', 'halo_rich')):
            m = t[f'{name}_{case}'][3].sum(axis=0)
            total = m.sum(axis=1, keepdims=True)
            q = np.divide(m, total, out=np.full_like(m, np.nan), where=total > 0)
            ax = axs[a, b]
            img = ax.imshow(q.T, origin='lower', cmap='viridis', norm=Normalize(0, 1), aspect='auto')
            ax.set(title=f'{LABEL[CHANNELS.index(name)]} · {case.replace("_", " ")} · N = {census[name]:,}',
                   xlabel='Reference distance layer (kpc)', ylabel='Inferred distance layer (kpc)')
            tags = ['0–0.5', '0.5–1', '1–2', '2–5', '5–10', '10–20', '20–50', '50+']
            ax.set_xticks(np.arange(len(tags)), labels=tags, rotation=25, ha='right')
            ax.set_yticks(np.arange(len(tags)+1), labels=[*tags, 'No PDF'])
            fig.colorbar(img, ax=ax, pad=.02, label='Conditional probability')
            rows.extend(dict(reference=name, scenario=case, ref_layer=i, forecast_layer=j, weight=m[i, j], probability=q[i, j])
                        for i in range(m.shape[0]) for j in range(m.shape[1]))
    fig.suptitle('Reference-conditioned population migration across distance layers')
    save(fig, F, 'F06_population_response', rows)


def deep_fields():
    fig, axs = plt.subplots(3, 2, figsize=(13, 13), layout='constrained')
    rows = []
    for j, name in enumerate(('ELAIS-N1', 'E-COSMOS')):
        root = OUT / 'deep' / name
        a = table(root / 'photometry_agreement.csv')
        b = table(root / 'coverage.csv')
        ax, bx, cx = axs[:, j]
        for band, color in zip('grz', (BLUE, ORANGE, GREEN)):
            u = [r for r in a if r.get('filter') == band and np.isfinite(float(r['r_lo']))]
            x = intervals(u, 'r_lo', 'r_hi')
            ax.plot(x, [float(r['nmad']) for r in u], marker='o', color=color, label=band)
        ax.set(title=name, xlabel='Legacy Surveys observed r (mag)', ylabel='Photometric residual NMAD (mag)')
        ax.legend()
        c = [r for r in b if int(r['both_usable_grz']) >= 10]
        if c:
            x = intervals(c, 'low', 'high')
            n = np.array([int(r['both_usable_grz']) for r in c])
            for key, label, edge in (('hsc_compact', 'Deep compact', BLUE), ('hsc_star', 'Deep stellar label', ORANGE)):
                bx.plot(x, np.array([int(r[key]) for r in c])/n, marker='o', color=edge, label=f'{label}, N={n.sum():,}')
        bx.set(xlabel='Legacy Surveys observed r (mag)', ylabel='Fraction of usable matches', ylim=(0, 1.05))
        bx.legend()
        d = arrays(root / 'photdis_comparison.npz')
        eligible = d['external_comparison_supported'] & np.isfinite(d['qrf_mu'][:,2])
        density(fig, cx, d['external_mu'][eligible,2], d['qrf_mu'][eligible,2], np.linspace(5,20,76), np.linspace(5,20,76))
        cx.plot([5,20],[5,20],color=ORANGE,ls='--')
        cx.set(xlabel='HSC multicolour modulus (mag)', ylabel='Photdis modulus (mag)', title=f'Common support · N = {eligible.sum():,}')
        rows.extend(dict(field=name, **{k:v for k,v in r.items() if k != 'field'}) for r in [*a, *b])
    fig.suptitle('Independent deep-field photometry and morphology')
    save(fig, F, 'F07_deep_field_comparison', rows)


def gd1():
    t = structure_arrays()
    use = t['system'] == 'GD-1'
    source = t['phi1'][use]
    observed = 10**((t['mu'][use] - 10)/5)
    q = 10**((t['mu_qrf'][use] - 10)/5)
    q_pdf = t['pdf_windows'][use]
    order = np.argsort(source)
    fig, axs = plt.subplots(2, 1, figsize=(13, 10), sharex=True, layout='constrained')
    good = np.isfinite(q[:, 2])
    axs[0].plot(source[order], observed[order], color=ORANGE, label='Independent member distance track')
    axs[0].scatter(source[good], q[good, 2], s=13, color=BLUE, alpha=.5, label=f'Common QRF medians, N={good.sum():,}')
    axs[0].set(yscale='log', ylabel='Distance (kpc)', title=f'GD-1 · {use.sum():,} admitted members')
    axs[0].legend()
    axs[1].scatter(source[good], q_pdf[good, 0], color=BLUE, s=11, alpha=.4, label='Within 10% of reference track')
    axs[1].scatter(source[good], q_pdf[good, 1], color=GREEN, s=11, alpha=.4, label='5–10 kpc')
    axs[1].set(xlabel='Stream longitude ϕ₁ (deg)', ylabel='Photometric probability mass', ylim=(0, 1.05))
    axs[1].legend()
    rows = [dict(phi1=float(x), reference_kpc=float(d), photometric_kpc=float(y), near_track_pdf=float(p), five_ten_pdf=float(z))
            for x, d, y, p, z in zip(source, observed, q[:, 2], q_pdf[:, 0], q_pdf[:, 1])]
    save(fig, F, 'F08_gd1_distance_layer', rows)


def run(names):
    F.mkdir(parents=True, exist_ok=True)
    lock = check_templates()
    pairs = ('native_sky', 'photometric_seam', 'distances', 'calibration', 'cluster_sequences', 'migration', 'deep_fields', 'gd1')
    limited = names or pairs
    with plt.rc_context(STYLE):
        for choice in limited:
            if choice in ('distances', 'calibration'):
                globals()[choice](arrays(T / 'final_roster.npz'), arrays(T / 'same_star_distances.npz'))
            else:
                globals()[choice]()
    save_json(F / 'rendered.json', dict(style_lock=lock, script=sha(Path(__file__)), groups=limited,
              outputs={x.name: sha(x) for x in sorted(F.iterdir()) if x.suffix in ('.png', '.pdf', '.npz', '.csv')}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group', nargs='*')
    args = parser.parse_args()
    require_compute()
    run(args.group)
