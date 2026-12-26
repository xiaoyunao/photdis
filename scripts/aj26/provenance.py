"""Record hashes of compact inputs and check archived receipts. No source rows."""

from pathlib import Path
from importlib.metadata import version
import json, os, hashlib, platform
from prepare_deep_grids import HASHES

root = Path("manifests")
P, D = [Path(os.environ[k]) for k in ("P", "D")]


def sha(x):
    h = hashlib.sha256()
    with x.open("rb") as f:
        for b in iter(lambda: f.read(4194304), b""):
            h.update(b)
    return h.hexdigest()


facts = {
    "base": "719e79998a3cd149ba072382f34ae1d0dd439c8a",
    "local": {
        "python": platform.python_version(),
        **{
            p: version(p)
            for p in [
                "numpy",
                "scipy",
                "pandas",
                "healpy",
                "astropy",
                "requests",
                "beautifulsoup4",
            ]
        },
    },
    "allocation_environment_from_module": {
        "python": "3.14.7",
        "astropy": "8.0.1",
        "numpy": "2.5.3",
    },
    "repo": {},
    "private": {},
}
for name in (
    ["scripts/aj25/" + x + ".py" for x in ["p0", "rules", "review", "external"]]
    + ["docs/aj25/protocol.md"]
    + [
        "manifests/aj25/" + x
        for x in ["lock.json", "review.csv", "paired.csv", "migration.csv", "deep.csv"]
    ]
    + [
        "manifests/final_catalogue_20261208/" + x
        for x in [
            "prior_examples.npz",
            "prior_source_response.csv.gz",
            "prior_scenarios.csv",
            "HSC_independent_photometry.npz",
            "hsc_sources.json",
        ]
    ]
    + [
        "manifests/unified_sample_20261127/references/" + x + ".json"
        for x in ["spectra_matches", "spectra_sources", "positionless_gaia"]
    ]
    + [
        "manifests/unified_sample_20261127/training/scales.json",
        "manifests/scientific_closeout_20261129/deep/morphology_domains.csv",
        "manifests/science_closeout_20261208/prior_integrals.json",
        "manifests/science_closeout_20261208/inputs.json",
    ]
):
    facts["repo"][name] = sha(Path(name))
for path in (
    [P / "reports/aj25" / x for x in ["reference_q.npz", "pit.npz", "joined.npy"]]
    + [
        P / "data/science_closeout_20261208" / x
        for x in ["reference.npz", "reference_summary.npz"]
    ]
    + [D / x for x in ["rvs.npz", "ELAIS-N1.npz", "feh_correct.py"]]
):
    facts["private"][path.name] = sha(path)
assert sha(D / "data/science_closeout_20261208/prior_integrals/complete.json") == sha(
    root / "science_closeout_20261208/prior_integrals.json"
)
for field, hashes in HASHES.items():
    folder = root / "unified_sample_20261127/deep" / field
    for name in [
        "complete.json",
        "external_multicolour.json",
        "photometry_agreement.csv",
    ]:
        facts["repo"][str(folder / name)] = sha(folder / name)
    t = json.loads((root / "final_catalogue_20261208/hsc_sources.json").read_text())[
        field
    ]
    assert hashes == (t["raw_sha"], t["archived_input_sha"])
    facts["private"][field] = dict(
        t, **json.loads((folder / "complete.json").read_text())["products"]
    )
(root / "aj26/inputs.json").write_text(json.dumps(facts, indent=2) + "\n")
