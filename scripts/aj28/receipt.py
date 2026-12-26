"""Bind the compact review to inputs, without disclosing any sky keys."""

from footprint import X, Y, A, roster, sha, np, json, Path
from prepare import J
from review import seed
from importlib.metadata import version
import hashlib, platform


def receipt():
    assert seed == 20261225
    urls = {
        "sun.html": "https://nadc.china-vo.org/res/r101527/",
        "sun.pdf": "https://www.raa-journal.org/issues/all/2025/v25n3/202503/P020250401388823009048.pdf",
        "pal.pdf": "https://arxiv.org/pdf/2512.24109",
        "rr.pdf": "https://arxiv.org/pdf/2011.13930",
        "hugs.html": "https://archive.stsci.edu/prepds/hugs/",
    }
    for name in ["rr.tsv", "rr.meta"]:
        urls[name] = (X / name).read_text().split("#INFO\trequest=")[1].split()[0]
    for f in sorted(X.glob("*meth1.txt")):
        urls[f.name] = (
            "https://archive.stsci.edu/hlsps/hugs/"
            + f.name.split("_")[4]
            + "/"
            + f.name
        )
    assert len(urls) == 11
    inputs = [(J if k == "pal.pdf" else X) / k for k in urls]
    inputs += [
        X / k
        for k in ("orbits.txt", "lookup.npz", "window.npz", "prior.npz", "matched.npz")
    ]
    inputs += [
        J / k
        for k in (
            "queries.npz",
            "west.tsv",
            "late.tsv",
            "three_results_20261203/inputs/representative.npz",
        )
    ]
    inputs += [roster, A / "joined.npy"]
    manifests = [
        "aj27/inputs.json",
        "aj27/external_grids.npz",
        "final_catalogue_20261208/partition_index.csv",
        "three_results_20261203/input_receipt.json",
        "three_results_20261203/A_grz.json",
        "three_results_20261203/A_grzW1.json",
        "publication_closeout_20261201/hugs/anchor_selection.json",
        "unified_sample_20261127/calibration/fit/transform.npz",
        "unified_sample_20261127/training/scales.json",
    ]
    files = {p.name: sha(p) for p in inputs}
    assert (
        files["joined.npy"]
        == json.loads(Path("manifests/aj27/inputs.json").read_text())["sha256"][
            "joined.npy"
        ]
    )
    assert (
        "This dataset has not been officially published" in (X / "sun.html").read_text()
    )
    q = np.load(X / "lookup.npz")
    p = np.load(X / "window.npz")
    np.testing.assert_array_equal(p["digest"], q["sha"])
    assert len(set(q["sha"])) == 45 and np.all(np.char.strip(p["TYPE"]) == b"PSF")
    result = dict(
        base="9bfcdd90556c8f842a9dbedd3ee6d6d2105f0e6f",
        protocol="03d2eaca",
        coverage="e51d2410",
        review_date="2026-12-26",
        reference_urls=urls,
        policy="https://rubinobservatory.org/for-scientists/data-products/recent-data-releases",
        sha256=files,
        repository={k: sha(Path("manifests") / k) for k in manifests},
        summary_files=len(q["sha"]),
        ordered_summary_sha256_bundle=hashlib.sha256(
            "".join(q["sha"]).encode()
        ).hexdigest(),
        production_window=len(p["TYPE"]),
        missing_type=0,
        non_psf=0,
        interactive_allocation=63932895,
        batch_submissions=0,
        python=platform.python_version(),
        packages={
            k: version(k)
            for k in ["numpy", "pandas", "scipy", "astropy", "healpy", "matplotlib"]
        },
    )
    (Y / "inputs.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    receipt()
