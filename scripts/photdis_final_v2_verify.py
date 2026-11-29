"""Check the final compact deliverables against the frozen catalogue and source tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from PIL import Image
from pypdf import PdfReader

HERE=Path(__file__).resolve().parents[1]
SIZES=(("01",116),("02",88),("03",106),("04",99),("05",122),("06",130),("07",90),("A1",98),("A2",102))


def digest(path):
    return hashlib.file_digest(path.open("rb"),"sha256").hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def verify(orig, paper, evidence, figures):
    frozen=HERE/"manifests/unified_sample_20261127"
    record=json.loads((evidence/"population/complete.json").read_text())
    for name,h in record["frozen"].items():
        p=frozen/name
        if p.is_file():
            assert digest(p)==h,(name,digest(p),h)
    for group in ("population","branches"):
        folder=evidence/group
        for name,h in json.loads((folder/"complete.json").read_text())["outputs"].items():
            assert digest(folder/name)==h,(group,name)
    sample=json.loads((frozen/"sample/complete.json").read_text())
    assert sample["totals"]["sample"]==293399980
    m=table(evidence/"population/responses.csv")
    checks=[]
    with np.load(evidence/"population/migration_conditionals.npz") as z:
        for ref in ("specdis","spdist"):
            for scenario in ("empirical","disk_rich","halo_rich"):
                prefix=f"{ref}_{scenario}"
                matrix=z[prefix]
                soft=(matrix[3,:,:,4]/matrix[3,:,:,4].sum()).sum(axis=0)
                cdf=z[f"{prefix}_distance_cdf"]
                assert cdf[0,1]<.005 and cdf[-1,1]>.995
                assert np.min(np.diff(cdf[:,1]))>=-1.e-10
                np.testing.assert_allclose(cdf[np.searchsorted(cdf[:,0],[5.,10.]),1],[soft[:4].sum(),soft[:5].sum()])
                for tag,total in (("below_5",soft[:4].sum()),("5_10",soft[4]),("above_10",soft[5:].sum())):
                    row=next(v for v in m if v["reference"]==ref and v["scenario"]==scenario and
                      v["definition"]=="integrated_reference_and_prediction" and v["response"]=="predicted_5_10_from_reference_"+tag)
                    np.testing.assert_allclose(total,float(row["estimate"]))
                checks.append(prefix)
    val=json.loads((evidence/"branches/complete.json").read_text())
    assert (val["gaia_n"],val["supported"],val["historical47"])==(447,292,47)
    assert not val["candidate_entry"] and not any(r["targets_matched"] for r in val["matched"])
    anchor=json.loads((evidence/"systems/anchor_selection.json").read_text())
    assert not anchor["chosen"]
    joined=table(evidence/"branches/white_dwarf_crossmatch.csv")
    assert len(joined)==447 and sum(r["historical47"]=="True" and float(r["Pwd"] or 0)>.75 for r in joined)==33
    assert all(r["TYPE"]=="PSF" for r in joined+table(evidence/"systems/anchor_matches.csv"))
    report={}
    for key,height in SIZES:
        f=next(figures.glob(f"Fig{key}_*.pdf"))
        p=f.with_suffix(".png")
        info=PdfReader(f)
        assert len(info.pages)==1
        page=info.pages[0]
        np.testing.assert_allclose([float(page.mediabox.width),float(page.mediabox.height)],
                                   np.array([178,height])*72/25.4,atol=.006)
        assert not re.search(r"[\u4e00-\u9fff]", page.extract_text())
        image=Image.open(p)
        assert abs(image.info["dpi"][0]-300)<.02
        np.testing.assert_allclose(image.size,np.array([178,height])*300/25.4,atol=1.)
        assert f.read_bytes()==(paper/"figures"/f.name).read_bytes()
        report[f.name]=dict(pdf_sha256=digest(f), png_sha256=digest(p), width_mm=178,height_mm=height)
    former=(orig/"manuscript.tex").read_text()
    revised=(paper/"manuscript.tex").read_text()
    for field in ("title","shorttitle","shortauthors","author","affiliation","email"):
        pat=rf"^\\{field}\{{.*\}}$"
        assert re.findall(pat,former,re.M)==re.findall(pat,revised,re.M)
    assert "Data and Code Availability" not in revised
    tex="\n".join(p.read_text() for p in (paper/"sections").glob("*.tex"))
    assert tex.count("FigA1_sky_footprint.pdf")==1
    assert "retain the published spectroscopic scales" not in tex
    old=(paper/"sections/04_field.tex").read_text()
    assert "color-and-magnitude control group" not in old
    assert not re.search(r"undefined references|undefined citations|Overfull \\hbox",(paper/"manuscript.log").read_text())
    pdf=PdfReader(paper/"manuscript.pdf")
    assert all(len(page.extract_text().strip())>80 for page in pdf.pages)
    return dict(migration_scenarios=checks,figures=report,manuscript_pages=len(pdf.pages),manuscript_sha256=digest(paper/"manuscript.pdf"))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("original","paper","evidence","figures","manifest"):
        parser.add_argument(key,type=Path)
    p=parser.parse_args()
    summary=verify(p.original,p.paper,p.evidence,p.figures)
    p.manifest.write_text(json.dumps(summary,indent=2)+"\n")
    print(len(summary["figures"]),"plates;",summary["manuscript_pages"],"PDF pages;",
          len(summary["migration_scenarios"]),"CDF/migration combinations")
