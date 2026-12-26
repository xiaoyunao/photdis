"""Audit the private projections and stamp only aggregate checks and digests."""

import hashlib, json, platform, sys
from pathlib import Path
from importlib.metadata import version
from prepare import J, H, pd, np, os
from p0 import frame, A, B, D, M
from astropy.io import fits
from locus import models, sha


def fetch():
    import requests

    cfg = json.loads(Path("configs/unified_sample_20261127.json").read_text())[
        "deep_fields"
    ]["E-COSMOS"]
    ra, dec = cfg["ra"], cfg["dec"]
    if not (J / "pointing.npy").exists():
        np.save(J / "pointing.npy", [ra, dec])
    cols = "RAJ2000,DEJ2000,gmag,rmag,imag,zmag,Ar,Az,pmRA,e_pmRA,pmDE,e_pmDE,Dist,MJD"
    for name, src, extra in [
        ("west", "141/97/catalog", "ObjID,MJDr,Plate,Fiber,q,SpT,pmOK,WDM,r22"),
        (
            "late",
            "153/92/lmovers",
            "objID,e_Dist,Dt,src,fWcc,fWe,QW,f2c,f2e,Q2,Temp,imag0,zmag0",
        ),
    ]:
        dest = J / (name + ".tsv")
        if dest.exists():
            continue
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/"
            + src
            + "&-out.max=100000&-out="
            + cols
            + ","
            + extra,
            timeout=130,
        )
        r.raise_for_status()
        with dest.open("xb") as f:
            f.write(r.content)
    if not (J / "acs2.csv").exists():
        sql = f"SELECT ra,dec,mag_auto,mu_class,flags FROM acs_iphot_sep07 WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.48)) AND mag_auto<24.5"
        r = requests.get(
            "https://irsa.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&MAXREC=100000&QUERY="
            + requests.utils.quote(sql),
            timeout=130,
        )
        r.raise_for_status()
        with (J / "acs2.csv").open("xb") as f:
            f.write(r.content)


def audit():
    j = np.load(A / "joined.npy")
    files = [
        A / "joined.npy",
        B / "coverage_standardized_weights.npz",
        M / "field_figure_inputs.npz",
        M / "external_validation.csv",
        M / "partition_index.csv",
        Path("manifests/unified_sample_20261127/calibration/fit/transform.npz"),
        Path("manifests/unified_sample_20261127/training/scales.json"),
        Path(os.environ["D"]) / "ELAIS-N1.npz",
    ]
    for k in ["reference", "coverage"]:
        p = frame(k)
        t = j[np.searchsorted(j["ls_id"], p["ls_id"])]
        np.testing.assert_array_equal(t["ls_id"], p["ls_id"])
        np.testing.assert_array_equal(t["r"], p["common_observed_r"])
        np.testing.assert_allclose(t["w"], p["w"], atol=1e-12)
        np.testing.assert_allclose(5 * np.log10(t["d"]) + 10, p["q"][:, 2], atol=1e-10)
        np.testing.assert_array_equal(t["ir"], p["use_w1"] & p["sel"]["all"])
        files.extend([B / (k + ".npz"), A / (k + "_q.npz")])
    g = J / "three_results_20261203/inputs"
    f = g / "fixed_review_fields.npz"
    assert (
        sha(f)
        == json.loads((models / "input_receipt.json").read_text())[
            "fixed_review_fields"
        ]["sha256"]
    )
    with np.load(f) as a, np.load(M / "field_figure_inputs.npz") as b:
        np.testing.assert_array_equal(a["ls_id"], b["ls_id"])
        np.testing.assert_array_equal(a["use_w1"], b["use_w1"])
        assert (a["TYPE"] == b"PSF").all()
    files.extend([f, g / "representative.npz"])
    files.extend(
        [
            J / file
            for file in [
                "cosmos.npz",
                "spectra.npz",
                "queries.npz",
                "acs2.csv",
                "late.tsv",
                "west.tsv",
            ]
        ]
    )
    for field in ("E-COSMOS", "ELAIS-N1"):
        rel = Path("data/unified_sample_20261127/deep") / field
        files.extend(
            [
                D / rel / "matched.npz",
                Path(os.environ["D"]) / rel / "candidate_matches.npz",
                D
                / "data/scientific_closeout_20261129/deep"
                / (field + "_figure_inputs.npz"),
            ]
        )
    info = {}
    for path in files:
        key = (
            path.name
            if path.name not in ("matched.npz", "candidate_matches.npz")
            else path.parent.name + "/" + path.name
        )
        info[key] = sha(path)
    report = dict(
        python=platform.python_version(),
        packages={
            k: version(k) for k in ["numpy", "pandas", "scipy", "astropy", "healpy"]
        },
        sha256=info,
    )
    for side in ["north", "south"]:
        path = J / (side + ".head")
        with fits.open(path) as hdus:
            h = hdus[1]
            a = np.frombuffer(
                path.read_bytes(),
                dtype=h.columns.dtype.newbyteorder(">"),
                offset=h.fileinfo()["datLoc"],
                count=120,
            )
            ep = a["REF_EPOCH"][a["REF_CAT"] == b"G3"]
            assert len(ep) and (ep == 2016).all()
            report[side + "_G3_2016_in_120"] = len(ep)
            info[path.name] = sha(path)
    parts = np.load(J / "queries.npz")["parts"]
    report["projection_bundle"] = hashlib.sha256(
        "".join(sha(J / (part + ".npz")) for part in parts).encode()
    ).hexdigest()
    (H / "inputs.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["fetch"]:
        fetch()
    else:
        audit()
