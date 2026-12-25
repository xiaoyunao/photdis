"""Vectorized selection. FITS input arrays require logical T/F decoding."""

import numpy as np

names = ["all", "w20", "w15", "single", "w20single", "w20sn", "w20colour", "w20ir"]
bins = ["lt18", "18-20", "20-21", "21-22", "22-23"]


def masks(ok, w, multi, sn, gr, ir):
    h = ok & (w <= 0.2)
    return dict(
        zip(
            names,
            [
                ok,
                h,
                ok & (w <= 0.15),
                ok & ~multi,
                h & ~multi,
                h & (sn >= 20),
                h & (gr >= 0.5) & (gr < 1.4),
                h & ir,
            ],
        )
    )


def released(a):
    sn = np.minimum.reduce(
        [a["FLUX_" + k] * np.sqrt(a["FLUX_IVAR_" + k]) for k in "GRZ"]
    )
    w = (a["DIST_P84_KPC"] - a["DIST_P16_KPC"]) / (2 * a["DIST_P50_KPC"])
    return masks(
        a["HAS_PDF"], w, a["MULTIMODAL"], sn, a["MAG0_G"] - a["MAG0_R"], a["W1_USED"]
    )
