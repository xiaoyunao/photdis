"""Check the compact frozen evidence, without evaluation data or an allocation."""

from pathlib import Path
import hashlib, json
import pandas as pd
import numpy as np
from PIL import Image


def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def check():
    src = Path("manifests/final_catalogue_20261208")
    compact = Path("manifests/aj25")
    docs = Path("docs/aj25/release")
    files = json.loads((src / "release_checksums.json").read_text())
    for filename, digest in files.items():
        assert sha(filename) == digest, filename
    baseline = json.loads((docs / "complete.json").read_text())
    assert sha(docs / "partition_index.csv") == baseline["partition_index_sha256"]
    assert len(pd.read_csv(docs / "columns.csv")) == 67
    rows = pd.read_csv(docs / "partition_index.csv")
    targets = {
        p: h
        for h, p in (s.split() for s in (docs / "SHA256SUMS").read_text().splitlines())
    }
    assert len(targets) == 3460
    for k in ["pdf", "fits"]:
        assert all(
            targets[f] == h and len(bytes.fromhex(h)) == 32
            for f, h in zip(rows[k], rows[k + "_sha256"])
        )
    lock = json.loads((compact / "lock.json").read_text())
    assert lock["protocol"] == sha("docs/aj25/protocol.md")
    assert len(set(lock["development"]) | set(lock["review"])) == 85
    assert not set(lock["development"]) & set(lock["review"])
    assert set(lock["rules"].values()) == {"w20"}
    exact = pd.read_csv(compact / "exact.csv").set_index(["side", "r"])
    both = exact.loc["both"]
    np.testing.assert_array_equal(both, exact.loc["north"] + exact.loc["south"])
    assert both.parent.sum() == baseline["sources"] == 293399980
    assert both.pdf.sum() == baseline["pdfs"] == 266101366
    assert list(both.loc["18-20"]) == [60542266, 59660064, 42026834, 28286999, 0]
    selected = (
        pd.read_csv(compact / "review.csv")
        .query("group=='all' and rule=='w20' and r=='18-20'")
        .set_index("channel")
        .loc[["specdis", "spdist", "gaia"]]
    )
    assert list(selected.n) == [6358, 5030, 2653]
    assert list(selected.bias_d_hi > 0.05) == [False, True, True]
    np.testing.assert_allclose(
        100 * selected[["bias_d", "scatter", "tail"]],
        [[0.23, 10.98, 1.51], [4.09, 11.72, 1.42], [4.29, 12.96, 2.41]],
        atol=0.005,
    )
    cross = pd.read_csv(compact / "crosscheck.csv")
    assert cross.n.sum() == 361450 and not cross.filter(regex="_diff").values.any()
    readback = pd.read_csv(compact / "readback.csv")
    assert readback.verified_pdf.sum() == 13611 and readback.n.sum() == 15236
    assert readback.max_dmu.max() < 1e-5 and readback.max_layer.max() < 1e-12
    for stem in ["Fig04", "Fig05", "Fig06", "FigA1"]:
        f = Path("figures/aj25") / stem
        with Image.open(f.with_suffix(".png")) as image:
            assert min(image.info["dpi"]) >= 300 and image.width >= 2100
            image.verify()
        assert f.with_suffix(".pdf").read_bytes().startswith(b"%PDF")
    print(
        len(files),
        "verified baseline checksums, 3460 indexed product hashes, selection, readback and 4 plates OK",
    )


if __name__ == "__main__":
    check()
