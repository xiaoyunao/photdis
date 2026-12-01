"""Read a source from a Photdis unified-production NPZ partition with NumPy."""

import argparse
import json
from pathlib import Path

import numpy as np

DISTANCE_EDGES = np.array([0., .5, 1., 2., 5., 10., 20., 50., np.inf])
PROBABILITIES = [.025, .16, .50, .84, .975]


def distance(mu):
    return np.power(10., (np.asarray(mu) - 10.) / 5.)


def quantiles(edges, mass):
    cdf = np.r_[0., np.cumsum(mass, dtype='f8')]
    cdf /= cdf[-1]
    i = np.searchsorted(cdf, PROBABILITIES, side="left").clip(1, len(mass)) - 1
    return edges[i] + np.diff(edges)[i] * (PROBABILITIES - cdf[i]) / (cdf[i+1] - cdf[i])


def window(edges, mass, distances):
    with np.errstate(divide="ignore"):
        modulus = 10 + 5*np.log10(distances)
    cdf = np.r_[0., np.cumsum(mass, dtype='f8')]
    return np.diff(np.interp(modulus, edges, cdf / cdf[-1]))


def files(root, partition):
    photo = root / "sample" / "partitions" / partition / "sources.npz"
    state = root / "production" / "production" / partition
    return photo, state / "states.npz", state / "histograms.npz"


def read_source(root, partition, ls_id, bounds):
    photo, state, pdf = files(root, partition)
    with np.load(photo, allow_pickle=False) as p, np.load(state, allow_pickle=False) as s:
        assert p["ls_id"].dtype == s["ls_id"].dtype == np.dtype("int64")
        j = np.flatnonzero(p["ls_id"] == np.int64(ls_id))
        if len(j) != 1:
            raise ValueError(f"Expected one LS_ID {ls_id}, found {len(j)}")
        row = int(j[0])
        assert s["ls_id"][row] == ls_id and p["TYPE"][row] == s["TYPE"][row] == b"PSF"
        assert p["source_id"][row] == s["source_id"][row]
        state_code = int(s["state"][row])
        result = dict(ls_id=str(ls_id), gaia_dr3_id=str(int(p["source_id"][row])), partition=partition,
                      row=int(p["production_row"][row]) if "production_row" in p else row,
                      ra_deg=float(p["RA"][row]), dec_deg=float(p["DEC"][row]), ebv=float(p["EBV"][row]),
                      common_observed_r=float(p["common_observed_r"][row]), state=state_code,
                      common_mag0=p["common_mag0"][row].tolist())
        old_quantiles, old_layers, hard = s["mu_quantiles"][row], s["layer_probs"][row], int(s["hard_layer"][row])
    with np.load(pdf, allow_pickle=False) as h:
        found = np.flatnonzero(h["row"] == row) if "row" in h else np.empty(0, "i8")
        if state_code == 0:
            assert len(found) == 0 and np.isnan(old_quantiles).all() and np.isnan(old_layers).all() and hard == -1
            return dict(result, distance_quantiles_kpc=None, window_probability=None, layer_probabilities=None)
        assert len(found) == 1 and state_code in (1, 2)
        i = int(found[0])
        assert h["ls_id"][i] == ls_id and h["TYPE"][i] == b"PSF"
        mass = h["mass"][i]
        assert (mass >= 0).all() and abs(mass.sum(dtype='f8') - 1) <= 1e-7
        left = h["mu_left"][i]
        edges = float(left) + np.arange(int(h["n_bins"])+1)*float(h["bin_width"])
    reconstructed = quantiles(edges, mass)
    np.testing.assert_allclose(window(edges, mass, DISTANCE_EDGES), old_layers, atol=4e-5, rtol=0)
    # Both the origin and stored quantiles are rounded to float32. Allow their
    # half-ULPs plus the near-unity float32 row-mass representation error.
    roundoff = .5*np.abs(np.spacing(left)) + .5*np.abs(np.spacing(old_quantiles))
    mass_cast_error = np.abs(np.cumsum(mass, dtype="f8")) * np.finfo("f4").eps
    f = np.searchsorted(edges, reconstructed, side="right").clip(1, len(mass))-1
    tolerance = roundoff + mass_cast_error[-1]*(edges[1] - edges[0])/mass[f] + 1e-12
    assert np.all(abs(reconstructed - old_quantiles) <= tolerance)
    assert hard == np.searchsorted(DISTANCE_EDGES, distance(old_quantiles[2]), side="right") - 1
    return dict(result, distance_quantiles_kpc=distance(reconstructed).tolist(),
                quantile_error_mag=float(np.max(abs(reconstructed - old_quantiles))),
                layer_error=float(np.max(abs(window(edges, mass, DISTANCE_EDGES) - old_layers))),
                window_kpc=list(bounds), window_probability=float(window(edges, mass, bounds)[0]),
                layer_probabilities=window(edges, mass, DISTANCE_EDGES).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("partition")
    parser.add_argument("ls_id", type=int)
    parser.add_argument("--window", nargs=2, type=float, default=(5., 10.))
    args = parser.parse_args()
    if not 0 <= args.window[0] < args.window[1]:
        parser.error("Use a positive-width, nonnegative distance window in kpc")
    print(json.dumps(read_source(args.root, args.partition, args.ls_id, args.window), indent=2))
