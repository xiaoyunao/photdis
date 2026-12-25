from pathlib import Path
import json, hashlib
import pandas as pd
from shutil import copyfile

M = Path("manifests/final_catalogue_20261208")
D = Path("docs/aj25/release")
spec = json.loads((M / "field_dictionary.json").read_text())
desc = {
    "LS_ID": "Legacy source key (RELEASE << 40) | (BRICKID << 20) | OBJID. Preserve as int64.",
    "SOURCE_ID": "Gaia source identifier from G3 reference match, zero otherwise. Preserve as int64.",
    "TYPE": "Legacy Surveys morphology, PSF throughout",
    "RA": "ICRS right ascension",
    "DEC": "ICRS declination",
    "L": "Galactic longitude",
    "B": "Galactic latitude",
    "EBV": "SFD E(B-V) along the line of sight",
    "MASKBITS": "DR11 image-quality bit field",
    "R_NATIVE": "Observed native r magnitude",
    "R_COMMON": "Observed r in the common southern-equivalent system",
    "NOBS": "Number of observations",
    "FLUX": "Native observed flux",
    "FLUX_IVAR": "Inverse variance of native flux",
    "MW_TRANSMISSION": "Milky Way transmission fraction used to correct observed flux",
    "MAG0": "Extinction-corrected magnitude in the common optical system",
    "FRACMASKED": "Profile-weighted masked fraction",
    "FRACIN": "Fraction of model flux in the fitted region",
    "FRACFLUX": "Profile-weighted neighbour flux relative to the source",
    "PSFDEPTH": "Point-source depth expressed as inverse flux variance",
    "WISEMASK": "WISE image-mask flags",
}
for col in spec["columns"]:
    k = col["name"]
    if col["description"].startswith("Frozen"):
        if k in desc:
            col["description"] = desc[k]
        else:
            base, b = k.rsplit("_", 1)
            col["description"] = desc[base] + " in " + b
    if k == "EBV":
        col["unit"] = "mag"
    if not col["unit"]:
        col["unit"] = "dimensionless or categorical"
    if k.startswith("DIST_P"):
        col["description"] += " percent"
    if k == "MULTIMODAL":
        col["description"] = (
            "Secondary mode at least 2 mag away with >=0.20 probability in its +/-0.5 mag window. False without PDF."
        )
    col["missing"] = (
        "NaN without support"
        if k.startswith(("DIST_", "MU_", "LAYER_"))
        else (
            "-1 without support"
            if k in ["PDF_ROW", "HARD_LAYER"]
            else (
                "0 without G3 match"
                if k == "SOURCE_ID"
                else "See README for input and flag conventions"
            )
        )
    )
(D / "dictionary.json").write_text(json.dumps(spec, indent=2))
pd.DataFrame(spec["columns"]).to_csv(D / "columns.csv", index=False)
i = pd.read_csv(M / "partition_index.csv")
assert len(i) == 1730 and i.rows.sum() == 293399980 and i.supported.sum() == 266101366
with (D / "SHA256SUMS").open("w") as f:
    for row in i.to_dict("records"):
        for k in ["fits", "pdf"]:
            f.write(row[k + "_sha256"] + "  " + row[k] + "\n")
for k in [
    "partition_index.csv",
    "complete.json",
    "distance_layers.csv",
    "magnitude_counts.csv",
]:
    copyfile(M / k, D / k)
assert (
    hashlib.sha256((D / "partition_index.csv").read_bytes()).hexdigest()
    == json.load(open(M / "complete.json"))["partition_index_sha256"]
)
