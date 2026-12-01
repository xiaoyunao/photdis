"""Index compact native scientific evidence for the unified catalogue reader."""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
M = ROOT/"manifests"


def sources(path, select):
    with (M/path).open() as f:
        return [(i, row) for i, row in enumerate(csv.DictReader(f), 2) if select(row)]


def run():
    domains=[]
    ref="scientific_closeout_20261129/references"
    current="photdis_final_v2"
    prior="publication_closeout_20261201"
    p=f"{ref}/weighted_distances.csv"
    for i,r in sources(p,lambda q:q["reference_scale"]=="common" and q["cohort"]=="own"
                       and q["method"]=="qrf" and q["design"]=="reference_ipw"
                       and q["coordinate"] in ("all","magnitude","magnitude_population")):
        domains.append(dict(channel=r["reference"], domain=r["cell"],region=r["region"],
                     reference_relation="spatial_holdout", supported_quantity="individual_distance",
                     requested=r["eligible"],subjects=r["n"],ess=r["ess"],blocks=r["blocks"],unsupported=r["unsupported"],
                     bias_mu_mag=r["bias_mu"],sigma_rel=r["relative_nmad"],tail_abs_mu_gt_1=r["severe_fraction"],
                     reference_center68=r["center68"],reference_center95=r["center95"],
                     interval_width68_mag=r["width68"], interval_width95_mag=r["width95"],
                     weighting="reference_ipw",source=f"manifests/{p}",csv_line=i))
    p=f"{ref}/probability_validation.csv"
    for i,r in sources(p,lambda q:q["scale"]=="common" and q["design"]=="reference_ipw"):
        domains.append(dict(channel=r["reference"],domain=f'{r["r_lo"]}:{r["r_hi"]}',
                     reference_relation="spatial_holdout",supported_quantity=r["metric"],
                     subjects=r["n"],ess=r["ess"],blocks=r["blocks"],estimate=r["mean"],
                     lower95=r["mean_lower95"],upper95=r["mean_upper95"],weighting="reference_ipw",
                     source=f"manifests/{p}",csv_line=i))
    p="scientific_closeout_20261129/systems/cluster_sequence_statistics.csv"
    for i,r in sources(p,lambda q:q["cohort"]=="external_common_fit_disjoint"):
        domains.append(dict(channel=r["system"],domain=f'{r["r_low"]}:{r["r_high"]}/{r["phase"]}',
                     reference_relation=r["role"]+"_external_common_distance",supported_quantity="system_sequence_and_scatter",
                     requested=r["admitted"],subjects=r["n"],bias_mu_mag=r.get("median_mu_residual"),
                     sigma_rel=r.get("nmad_relative"),tail_abs_mu_gt_1=r.get("severe_fraction"),
                     reference_center68=r.get("coverage68"),reference_center95=r.get("coverage95"),
                     lower95=r["shared_bias_lower95"],upper95=r["shared_bias_upper95"],
                     estimate="median_mu_bias",shared_scale_sigma_mag=r["shared_scale_sigma"],
                     source=f"manifests/{p}",csv_line=i))
    p=f"{current}/systems/gd1_five_degree_audit.csv"
    for i,r in sources(p,lambda q:True):
        domains.append(dict(channel="GD-1",domain=f'{r["group"]}/{r["phi_lo"]}:{r["phi_hi"]}',
                     reference_relation="external_stream_track",supported_quantity="track_window_recovery",
                     requested=r["n"],subjects=r["n"],estimate=r["narrow_10_percent_pdf"],unit="effective_members",
                     source=f"manifests/{p}",csv_line=i))
    p=f"{prior}/hsc/hsc_magnitude_bins.csv"
    for i,r in sources(p,lambda q:True):
        domains.append(dict(channel=r["field"],domain=r["magnitude_bin"],
                     reference_relation="heldout_HSC_Gaia_signed_parallax_intersection",supported_quantity="signed_parallax_collective_scale",
                     requested=r["hsc_supported"],subjects=r["n"],ess=r["source_kish_ess"],blocks=r["blocks"],
                     estimate=r["gain"],lower95=r["low95"],upper95=r["high95"],unit="nat/source",
                     grade=r["grade"], photdis_hsc_pdf_pairs=r["photdis_pdf_paired"],
                     source=f"manifests/{p}",csv_line=i))
    p=f"{prior}/hugs/anchor_coverage.csv"
    for i,r in sources(p,lambda q:True):
        domains.append(dict(channel=r["system"],domain=f'{r["LS_r_low"]}:{r["LS_r_high"]}',
                     reference_relation="external_system_coverage",supported_quantity="role_and_blend_qualified_PDF_coverage",
                     requested=r["unique_S"],subjects=r["independent_unblended_PDF"],
                     source=f"manifests/{p}",csv_line=i))
    p=f"{current}/population/responses.csv"
    for i,r in sources(p,lambda q:"giant_reference_5_10" in q["response"] or "ref_5_10" in q["response"] or
                      "reference_5_10" in q["response"]):
        domains.append(dict(channel=r["reference"],domain=f'{r["scenario"]}/{r["definition"]}/{r["response"]}',
                     reference_relation="conditional_reference_population",supported_quantity="response_probability",
                     blocks=r["occupied_blocks"],estimate=r["estimate"],lower95=r["lower95"],upper95=r["upper95"],
                     denominator_weight=r["denominator"],weighting=r["scenario"],unit="fraction",
                     source=f"manifests/{p}",csv_line=i))
    keys=list(dict.fromkeys(k for row in domains for k in row))
    with (ROOT/"publication_closeout_unified/validation_domains.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=keys,lineterminator="\n")
        writer.writeheader()
        writer.writerows(domains)


if __name__=="__main__":
    run()
