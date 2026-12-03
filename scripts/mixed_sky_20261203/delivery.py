"""Check comparison identities, archive links, figure files, and table checksums."""
import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[2]
GROUP = "mixed_sky_20261203"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_auxiliary(tables, pairs_directory):
    verified = []
    for role in ("development_fields", "fixed_review_fields"):
        name = f"auxiliary_{role}"
        path = pairs_directory / f"{name}_pairs.npz"
        domains = pd.read_csv(tables / f"{name}_domains.csv.gz")
        assert len(domains) == 6
        with np.load(path) as pairs:
            for row in domains.itertuples():
                indices = pairs[row.pair]
                for key in ("ls_id", "weight"):
                    values = np.ascontiguousarray(pairs[key][indices])
                    assert hashlib.sha256(values.view("u1")).hexdigest() == getattr(row, key)
        verified.append(dict(role=role, pairs=len(domains), sha256=digest(path)))
    return verified


def run(pairs_directory):
    tables = ROOT / "manifests" / GROUP
    figures = ROOT / "figures" / GROUP
    docs = ROOT / "docs" / GROUP
    validation = json.loads((tables / "validation.json").read_text())
    resources = json.loads((tables / "resource_usage.json").read_text())
    assert len(validation["models"]) == 4 and validation["forecasts"] == 32
    assert not resources["unfinished"]
    auxiliary = verify_auxiliary(tables, pairs_directory)
    links_checked = {}
    for document in [*docs.glob("*.md"), figures / "README.md"]:
        links = re.findall(r"\]\(([^)]+)\)", document.read_text())
        paths = [(document.parent / url.split("#")[0]).resolve() for url in links
                 if "://" not in url and not url.startswith("#")]
        for path in paths:
            assert path.exists(), (document, path)
        links_checked[document.relative_to(ROOT).as_posix()] = len(paths)

    plates = []
    for pdf in sorted(figures.glob("*.pdf")):
        reader = PdfReader(pdf)
        assert len(reader.pages) == 1
        text = reader.pages[0].extract_text()
        assert len(text.strip()) > 50 and not re.search(r"[\u3400-\u9fff]", text)
        png = pdf.with_suffix(".png")
        with Image.open(png) as image:
            width, height = image.size
            dpi = image.info["dpi"]
            assert min(width, height) >= 1000 and all(abs(v - 300) < 0.2 for v in dpi)
        plates.append(dict(name=pdf.stem, width_px=width, height_px=height, dpi=dpi,
                           pdf=digest(pdf), png=digest(png)))
    assert len(plates) == 3
    files = {p.name: digest(p) for p in sorted(tables.iterdir())
             if p.is_file() and p.name != "delivery.json"}
    receipt = dict(base=validation["scientific_base"], protocol=validation["protocol"],
                   style_lock=digest(ROOT / "configs/v3_10_figure_style.json"),
                   render_code=digest(ROOT / "scripts" / GROUP / "plates.py"), figures=plates,
                   verified_doc_links=links_checked, auxiliary=auxiliary, tables=files)
    (tables / "delivery.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs_directory", type=Path,
                        help="NERSC experiment root or its two auxiliary_*_pairs.npz files")
    run(parser.parse_args().pairs_directory)
