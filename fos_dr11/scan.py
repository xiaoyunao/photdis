"""Screen original DR11 sweep records and cache only CMD inputs for the map."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path

from astropy.io import fits
import healpy as hp
import numpy as np
from photdis.stage1 import galactic, require_compute, tile_bounds, write_json

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("PHOTDIS_ROOT", HERE.parent))
OUT = HERE / "work"
NSIDE = 512
SIGMA_FACTOR = 2.5 / np.log(10)
SNR_MIN = 5.
DATA = ROOT / "data"
REGISTRY = DATA / "unified_sample_20261127/sweeps.json"
QUALITY = ("FLUX", "FLUX_IVAR", "NOBS", "MW_TRANSMISSION", "FRACFLUX", "ANYMASK")


def screen(rows, side, bounds, flow):
    at = np.arange(len(rows))

    def keep(label, good):
        nonlocal at
        flow[label] += int(len(at) - np.count_nonzero(good))
        at = at[good]

    def col(name):
        return rows[name][at]

    flow["raw"] += len(at)
    if "TYPE" not in rows.dtype.names:
        flow["missing_type"] += len(at)
        return None
    kind = np.char.strip(col("TYPE").astype("S4"))
    keep("missing_type", kind != b"")
    keep("non_psf", np.char.strip(col("TYPE").astype("S4")) == b"PSF")
    ra, dec = col("RA"), col("DEC")
    r0, d0, r1, d1 = bounds
    inside = ((ra-r0) % 360 < ((r1-r0) % 360 or 360)) & (dec >= d0) & ((dec < d1) | ((d1 == 90) & (dec == 90)))
    keep("outside_tile_or_release", inside & (col("RELEASE") == (11011 if side == "north" else 11010)))
    if len(at):
        is_north = (col("DEC") >= 32.375) & (galactic(col("RA"), col("DEC"))[1] > 0)
        keep("other_survey_owner", is_north == (side == "north"))
    for band in "GR":
        keep("bad_gr_photometry", (col("NOBS_"+band) > 0) & np.logical_and.reduce([
            np.isfinite(col(k+"_"+band)) & (col(k+"_"+band) > 0)
            for k in ("FLUX", "FLUX_IVAR", "MW_TRANSMISSION")]))
    for band in "GR":
        snr = col("FLUX_"+band).astype("f8") * np.sqrt(col("FLUX_IVAR_"+band))
        keep("low_gr_snr", snr >= SNR_MIN)
    for band in "GR":
        keep("gr_anymask", col("ANYMASK_"+band) == 0)
    for band in "GR":
        keep("gr_fracflux", col("FRACFLUX_"+band) < .05)

    def mag(band):
        return 22.5 - 2.5*np.log10(col("FLUX_"+band).astype("f8") / col("MW_TRANSMISSION_"+band))

    keep("g0_faint", mag("G") <= 23.5)
    flow["admitted"] += len(at)
    if not len(at):
        return None
    assert np.all(np.char.strip(col("TYPE").astype("S4")) == b"PSF")
    g = mag("G")
    return dict(TYPE=col("TYPE").astype("S4"), g=g.astype("f4"), gr=(g-mag("R")).astype("f4"),
                sigma=(SIGMA_FACTOR/(col("FLUX_G")*np.sqrt(col("FLUX_IVAR_G")))).astype("f4"),
                pixel=hp.ang2pix(NSIDE, col("RA"), col("DEC"), lonlat=True).astype("i4"))


def scan(source):
    path = Path(source["path"])
    dest = OUT / "selected" / (source["side"] + "_" + path.stem)
    marker = dest.with_suffix(".json")
    if marker.exists():
        prior = json.loads(marker.read_text())
        if prior["source"] != source or not dest.with_suffix(".npz").exists():
            raise RuntimeError(f"Changed inputs or incomplete cache at {dest}")
        return prior["flow"]
    stat = path.stat()
    assert (stat.st_size, stat.st_mtime_ns) == (source["bytes"], source["mtime_ns"])
    flow = Counter()
    parts = []
    with fits.open(path, memmap=True, character_as_bytes=True) as hdus:
        tab = hdus[1]
        size = tab.header["NAXIS2"]
        dtype = tab.data.dtype
        fields = ["RA", "DEC", "RELEASE"] + [q+"_"+b for b in "GR" for q in QUALITY]
        if "TYPE" in dtype.names:
            fields.append("TYPE")
        header = tab.header
        assert dtype.itemsize == header["NAXIS1"]
        scales = {}
        for key in fields:
            i = dtype.names.index(key) + 1
            if header.get(f"TSCAL{i}", 1) != 1 or header.get(f"TZERO{i}", 0) != 0:
                scales[key] = (header.get(f"TSCAL{i}", 1), header.get(f"TZERO{i}", 0))
        with path.open("rb") as stream:
            stream.seek(tab.fileinfo()["datLoc"])
            for start in range(0, size, 32768):
                n = min(32768, size-start)
                block = np.fromfile(stream, dtype=dtype, count=n)
                assert len(block) == n
                if scales:
                    # CFITSIO semantics for unsigned or scaled survey fields.
                    from numpy.core.records import fromarrays
                    values = [block[k].astype("f8") * scales[k][0] + scales[k][1]
                              if k in scales else block[k] for k in fields]
                    block = fromarrays(values, names=fields)
                result = screen(block, source["side"], tile_bounds(path), flow)
                if result is not None:
                    parts.append(result)
    assert sum(v for k,v in flow.items() if k != "raw") == flow["raw"] == size
    result = {k: np.concatenate([p[k] for p in parts]) if parts else np.empty(0, dtype=t)
              for k,t in (("TYPE","S4"),("g","f4"),("gr","f4"),("sigma","f4"),("pixel","i4"))}
    assert len(result["g"]) == flow["admitted"]
    np.savez(dest.with_suffix(".partial.npz"), **result)
    dest.with_suffix(".partial.npz").replace(dest.with_suffix(".npz"))
    write_json(marker, dict(source=source, flow=flow))
    return flow


if __name__ == "__main__":
    require_compute()
    sources = sorted(json.loads(REGISTRY.read_text()), key=lambda x: -x["bytes"])
    (OUT / "selected").mkdir(parents=True, exist_ok=True)
    total = Counter()
    with ProcessPoolExecutor(int(os.environ.get("FOS_WORKERS", 24))) as pool:
        jobs = [pool.submit(scan, s) for s in sources]
        for i, job in enumerate(as_completed(jobs), 1):
            total.update(job.result())
            if i % 50 == 0:
                print("screened", i, "/", len(sources), flush=True)
    write_json(OUT / "screening.json", dict(sweeps=len(sources), flow=total))
