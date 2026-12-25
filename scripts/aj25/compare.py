"""Pair the original and replacement vector pages at identical AASTeX width."""

import pymupdf as pdf
from pathlib import Path
import sys

dst = Path(sys.argv[1])
pairs = {
    "Fig04": "P1_physical_distance_validation",
    "Fig05": "P2_distance_prior_sensitivity",
    "Fig06": "Final_A_distance_selection",
    "FigA1": "FigA1_sky_footprint",
}
w = 513.11743 * 72 / 72.27
out = pdf.open()
for k, orig in pairs.items():
    old = pdf.open(f"figures/final_catalogue_20261208/{orig}.pdf")
    new = pdf.open("figures/aj25/" + k + ".pdf")
    height = max(t[0].rect.height * w / t[0].rect.width for t in (old, new))
    page = out.new_page(width=2 * w + 65, height=height + 66)
    for i, t in enumerate([old, new]):
        x = 20 + i * (w + 25)
        h = t[0].rect.height * w / t[0].rect.width
        page.insert_text(
            (x, 25),
            "Figure " + k[3:].lstrip("0") + "    /    " + ["Original", "Revised"][i],
            fontname="hebo",
            fontsize=11,
            color=(0.09, 0.20, 0.30),
        )
        y = 44 + (height - h) / 2
        page.show_pdf_page(pdf.Rect(x, y, x + w, y + h), t, 0)
    page.draw_line(
        (w + 32, 15), (w + 32, 50 + height), color=(0.8, 0.8, 0.8), width=0.45
    )
    page.get_pixmap(matrix=pdf.Matrix(1.25, 1.25)).save(dst / (k + "_pair.png"))
out.save(dst / "comparison.pdf", garbage=4, deflate=True)
