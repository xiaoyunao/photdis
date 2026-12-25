"""Read genuine released files, checking both data products, including missing PDFs."""

from pathlib import Path
import numpy as np
import pandas as pd
import hashlib, sys
from astropy.io import fits


def check(root, index):
    out = []
    for path in sorted((root / "fits").glob("*.fits")):
        p = path.stem
        spec = index.loc[p]
        pdf = root / "pdf" / (p + ".npz")
        for fn, sha in [(path, spec.fits_sha256), (pdf, spec.pdf_sha256)]:
            assert hashlib.sha256(fn.read_bytes()).hexdigest() == sha
        a = fits.getdata(path, 1)
        z = np.load(pdf)
        assert (a.TYPE == "PSF").all() and (z["TYPE"] == b"PSF").all()
        r = z["row"]
        assert np.array_equal(a.LS_ID, z["ls_id"]) and np.array_equal(
            a.ROUTE, z["route"]
        )
        assert np.array_equal(np.flatnonzero(a.HAS_PDF), r) and np.array_equal(
            a.PDF_ROW[r], np.arange(len(r))
        )
        assert np.array_equal(a.ROUTE % 2, a.HAS_PDF) and np.array_equal(
            a.ROUTE == 3, a.W1_USED
        )
        assert np.array_equal(a.ROUTE >= 2, a.W1_ELIGIBLE)
        bad = ~a.HAS_PDF
        assert (
            (a.PDF_ROW[bad] == -1).all()
            and np.isnan(a.DIST_KPC[bad]).all()
            and np.isnan(a.LAYER_PROB[bad]).all()
        )
        assert not a.MULTIMODAL[bad].any() and (a.HARD_LAYER[bad] == -1).all()
        m = z["mass"].astype(float)
        x = np.cumsum(m, 1)
        assert (m >= 0).all() and abs(x[:, -1] - 1).max() < 2e-7
        q = np.array([0.025, 0.16, 0.50, 0.84, 0.975])
        i = (x[:, :, None] >= q * x[:, [-1], None]).argmax(1)
        before = np.take_along_axis(np.c_[np.zeros(len(x)), x], i, axis=1)
        mu = z["mu_left"][:, None] + z["mu_step"] * (
            i + (q * x[:, [-1]] - before) / np.take_along_axis(m, i, axis=1)
        )
        err = abs(mu - z["mu"]).max()
        assert err < 1e-5
        for j, k in enumerate(["025", "16", "50", "84", "975"]):
            np.testing.assert_allclose(
                a["MU_P" + k][r], z["mu"][:, j], atol=1e-10, rtol=0
            )
            np.testing.assert_allclose(
                a["DIST_P" + k + "_KPC"][r],
                10 ** ((z["mu"][:, j] - 10) / 5),
                rtol=1e-10,
            )
        left = z["mu_left"][:, None] + z["mu_step"] * np.arange(m.shape[1])
        cdf = lambda b: (m * np.clip((b - left) / z["mu_step"], 0, 1)).sum(1)
        probs = np.diff(
            [
                cdf(b)
                for b in [
                    -np.inf,
                    *(10 + 5 * np.log10([0.5, 1, 2, 5, 10, 20, 50])),
                    np.inf,
                ]
            ],
            axis=0,
        ).T
        dif = abs(a.LAYER_PROB[r] - probs).max()
        assert dif < 3e-7
        out.append(
            dict(
                partition=p,
                n=len(a),
                verified_pdf=len(r),
                max_dmu=err,
                max_layer=dif,
                **{"route" + str(i): sum(a.ROUTE == i) for i in range(4)}
            )
        )
    return pd.DataFrame(out)


if __name__ == "__main__":
    t = check(
        Path(sys.argv[1]),
        pd.read_csv(
            "manifests/final_catalogue_20261208/partition_index.csv", index_col=0
        ),
    )
    assert len(t) == 2 and (t.filter(regex="route") > 0).all().all()
    print(t.to_string())
    t.to_csv("manifests/aj25/readback.csv", index=False)
