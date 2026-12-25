"""Run on a summary alone, or request one full distribution by zero-based row."""

import argparse
from pathlib import Path
import numpy as np
from astropy.io import fits


def select(a):
    psf = np.char.strip(a["TYPE"].astype("U")) == "PSF"
    r = a["R_COMMON"]
    w = (a["DIST_P84_KPC"] - a["DIST_P16_KPC"]) / (2 * a["DIST_P50_KPC"])
    return psf & a["HAS_PDF"] & (r >= 18) & (r < 20) & (w <= 0.20)


def posterior(a, i, path):
    if not 0 <= i < len(a):
        raise IndexError(i)
    if not a["HAS_PDF"][i]:
        assert a["PDF_ROW"][i] == -1
        return None
    j = int(a["PDF_ROW"][i])
    with np.load(path, allow_pickle=False) as z:
        assert j >= 0 and z["row"][j] == i
        assert z["ls_id"][i] == a["LS_ID"][i] and z["route"][i] == a["ROUTE"][i]
        mass = z["mass"][j].astype(float)
        edges = z["mu_left"][j] + float(z["mu_step"]) * np.arange(len(mass) + 1)
    assert np.isclose(mass.sum(), 1, rtol=0, atol=2e-7)
    return 10 ** ((edges - 10) / 5), mass


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("fits", type=Path)
    cli.add_argument("--row", type=int)
    args = cli.parse_args()
    a = fits.getdata(args.fits, 1)
    print("rows, selected", len(a), select(a).sum())
    if args.row is not None:
        value = posterior(
            a, args.row, args.fits.parent.parent / "pdf" / (args.fits.stem + ".npz")
        )
        if value is None:
            print("Unsupported")
        else:
            print("distance edges in kpc, bin mass", *value)
