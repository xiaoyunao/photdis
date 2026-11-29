# Final v2 numerical evidence

| Work package | Source-bound evidence |
| --- | --- |
| A | [Common-scale responses and paired sensitivity](population/responses.csv), [shared offset distributions](population/calibration_draws.npz), [offset-only responses](population/shared_offset_sensitivity.csv), [boundary sensitivity](population/boundary_sensitivity.csv), [reference-layer weights and ESS](population/reference_layer_support.csv), [luminosity distributions](population/weighted_luminosity.csv), [matrices and CDFs](population/migration_conditionals.npz), [deep-field spectral cross-check](deep/external_distance_overlap_common.csv) |
| B | [Selection freeze](systems/anchor_selection.json), [coverage](systems/anchor_coverage.csv), [role overlaps](systems/anchor_roles.csv), [unique matches](systems/anchor_matches.csv) |
| C | [Cohort and candidate decision](branches/complete.json), [caliper outcome](branches/match_summary.csv), [luminosity representation](branches/luminosity_representation.csv), [source identity joins](branches/gaia_447_identities.csv), [white dwarf candidate matches](branches/white_dwarf_crossmatch.csv) |
| D | [Exact Figure 1 display audit](coverage/figure1_exact_windows.csv), [GD-1 PDF mass and group support](systems/gd1_five_degree_audit.csv), [all figure inputs and audits](../../figures/photdis_final_v2/), [bundle checks](qa.json) |

The source-read order for the remote stages is the prior closeout checkout, frozen registry and fixed production products. Full reference files remain at NERSC. The source manuscript archive supplied by the author has SHA-256 5341c5e7a8ef86a51d2a429e39d99dda182282a253589a336107ec7976b5f290. The new task manuscript has SHA-256 f7eda9641d238e9737998a30bd193c4ba2daf2dffae925536bf25c2d275074f3.

Common-scale statistics retain all reference-qualified roster members and the fixed No PDF state. The block ledger retains all four meanings of hard versus integrated assignments. Offset draws perturb the shared scale of each catalogue against fixed predictions. Figure 5 uses integrated reference and prediction probabilities. The HUGS coverage ledger preserves the native membership denominator and reports F606W bins separately from LS observed r bins.
