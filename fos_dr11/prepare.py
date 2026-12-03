"""Build one display map from counts, imaging footprint and native PSF depth."""
import hashlib
import json
import os

import healpy as hp
import numpy as np

from scan import DATA, HERE, NSIDE, OUT, ROOT, require_compute, write_json


def smooth(values):
    return hp.smoothing(values, sigma=np.deg2rad(.2), iter=0)


def geometry(side):
    directory = DATA / "sky_sequence_20261119/area" / side
    path = directory / "geometry.npz"
    ref = json.loads((ROOT/"manifests/sky_sequence_20261119/area"/side/"complete.json").read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ref["outputs"][path.name]
    with np.load(path) as t:
        frac = hp.reorder(t["area"][0] / hp.nside2pixarea(NSIDE, degrees=True), n2r=True)
        depths = np.array([hp.reorder(a,n2r=True) for a in t["depth5"]])
    return frac, depths


def main():
    require_compute()
    with np.load(OUT / "channel_counts.npz") as t:
        hits, parent, nodes = t["sums"], t["parent"], np.bincount(t["channel"])
    # Randoms sample coverage at 2500/deg². Parent detections establish
    # coverage in small observed patches sporadically missed by randoms.
    n = hp.nside2npix(NSIDE)
    total_frac = np.zeros(n)
    smooth_frac = np.zeros(n)
    density_sum = np.zeros((3,n))
    scaled_sum = np.zeros((3,n))
    blend_sum = np.zeros(n)
    support = parent.sum(axis=0) > 0
    ra, dec = hp.pix2ang(NSIDE, np.arange(n), lonlat=True)
    lat = hp.Rotator(coord=["C","G"])(ra,dec,lonlat=True)[1]
    calibration = np.abs(lat) >= 20
    for center, radius in [((80.894,-69.756),6.5),((13.187,-72.829),5.)]:
        calibration[hp.query_disc(NSIDE,hp.ang2vec(*center,lonlat=True),np.deg2rad(radius))] = False
    metadata = {}
    for s,side in enumerate(["south","north"]):
        frac, depths = geometry(side)
        support |= frac > 0
        weight = np.maximum(smooth(frac), 0.)
        # Southern and northern survey depth distributions differ. Compare
        # deep pixels to their shallower reference only in well-covered sky.
        baseline = calibration & (weight >= .9) & (frac > 0) & np.isfinite(depths).all(axis=0)
        limits = np.median(depths[:,baseline], axis=1)
        deep = (depths >= limits[:,None]).all(axis=0)
        def mean_count(counts, subset):
            return counts[subset].sum() / frac[subset].sum()
        native = (frac > 0) | (parent[s] > 0)
        blend = np.where(native, np.maximum(weight,.1), 0.)
        blend_sum += blend
        shifts = []
        limits_bgr = []
        for c,z in enumerate(hits[s]/nodes[:,None]):
            shift = mean_count(z, baseline & ~deep) - mean_count(z, baseline & deep)
            corrected = z + np.where(deep, frac*shift, 0.)
            numerator = smooth(corrected)
            density_sum[c] += numerator
            values = numerator / np.maximum(weight,.1)
            values[weight < .1] = z[weight < .1]
            lo, hi = np.percentile(values[native & calibration], [.2, 93.])
            assert hi > lo
            scaled = np.clip((values-lo)/(hi-lo), 0, 1)
            scaled[values==0] = 0
            scaled_sum[c] += scaled*blend
            limits_bgr.append([float(lo),float(hi)])
            shifts.append(float(shift))
        total_frac += frac
        smooth_frac += weight
        metadata[side] = dict(BGR_percentile_limits=limits_bgr, deep_gr_5sigma_mag=limits.tolist(), deep_pixels_in_calibration=int((baseline & deep).sum()),
                              shallow_pixels_in_calibration=int((baseline & ~deep).sum()), BGR_offset_per_full_pixel=shifts)
    # Isolated source-only cells without a measurable surrounding random
    # footprint retain their uncorrected count rather than an unstable ratio.
    denominator = np.maximum(smooth_frac, .1)
    density = density_sum / denominator
    isolated = support & (smooth_frac < .1)
    density[:,isolated] = hits.sum(axis=0)[:,isolated]/nodes[:,None]
    assert np.all(np.isfinite(density[:,support]))
    rgb = np.zeros((n,3),"u1")
    assert np.array_equal(blend_sum > 0, support)
    rgb[support] = np.rint(255*scaled_sum[::-1,support].T/blend_sum[support,None]).astype("u1")
    np.savez_compressed(OUT/"display.npz", rgb=rgb, support=support)
    np.savez_compressed(OUT/"density.npz", mean_node_count_per_pixel_BGR=density.astype("f4"),
                        support=support, random_fraction=total_frac.astype("f4"), isolated=isolated)
    write_json(HERE/"display.json", dict(nside=NSIDE, ordering="RING", coords="ICRS", coverage_pixels=int(support.sum()),
        north_hemisphere_pixels=int((support & (dec>=0)).sum()), south_hemisphere_pixels=int((support & (dec<0)).sum()),
        display_pixel_area_deg2=float(support.sum()*hp.nside2pixarea(NSIDE,degrees=True)),
        random_imaging_area_deg2=float(total_frac.sum()*hp.nside2pixarea(NSIDE,degrees=True)),
        source_only_pixels=int((support & (total_frac==0)).sum()), unscaled_isolated_pixels=int(isolated.sum()),
        stretch="per native survey 0.2/93 percentiles outside plane and MCs, then apply across all observed pixels", native_depth=metadata, sigma_deg=.2, depth_calibration_abs_b_min=20,
        job=os.environ.get("SLURM_JOB_ID"), background="all observed DR11 pixels in RGB; uncovered sky transparent/white",
        inputs={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                for p in [HERE/"match.py",HERE/"scan.py",HERE/"prepare.py",HERE/"mist12_ps1.txt",
                          ROOT/"configs/halo_templates/mist10_a12_z0001_decam.txt",OUT/"channel_counts.npz"]}))


if __name__ == "__main__":
    main()
