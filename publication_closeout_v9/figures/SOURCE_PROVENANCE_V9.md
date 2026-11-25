# Source provenance for Photdis revision 9

## Version relationships

The article evaluates the frozen Photdis production predictions at commit `8706940843975e9f9af657ea298aa5b7c94f64bc` of `xiaoyunao/photdis`. The current evidence snapshot is `317d16f9c97760c12c098d029f76ebbed46f20e1`, which integrates the training-label/cluster analysis, nine-field signed-parallax tests, environment comparisons, catalogue summaries, population migration, and GD-1 counts.

The editorial baseline is the delivered `Photdis_AASTeX_v8_source.zip`, whose manuscript evidence snapshot was `cb2ffcd45b0214b9c623f20f6914bebbe8504f77`. Figure files retained from that archive preserve their original scientific inputs and display definitions. This v9 package includes their PDF exports.

Repository entry points at the current immutable snapshot:

- [Scientific report](https://github.com/xiaoyunao/photdis/blob/317d16f9c97760c12c098d029f76ebbed46f20e1/docs/science_closeout_20261120/report.md)
- [Methods and execution definitions](https://github.com/xiaoyunao/photdis/blob/317d16f9c97760c12c098d029f76ebbed46f20e1/docs/science_closeout_20261120/methods.md)
- [Figure and numerical-input index](https://github.com/xiaoyunao/photdis/blob/317d16f9c97760c12c098d029f76ebbed46f20e1/docs/science_closeout_20261120/figures.md)

## Included evidence

The local `evidence/science_closeout_20261120/` directory mirrors the compact results from `manifests/science_closeout_20261120/` at the current evidence commit. It includes catalogue/reference summaries, training Hess counts and sequence-bin summaries, signed-parallax simulations and observed scores, environment results, migration summaries, GD-1 counts, and execution/provenance records.

`evidence/cluster_depth_20261120/` contains the copied cluster-depth control results used by this revision. `evidence/native_luminosity_20261119/` preserves the low-dimensional luminosity-calibration decision. The accompanying JSON files preserve the corresponding configuration snapshots. `evidence/literature/` stores selected bibliographic metadata used in the reference check.

These are compact scientific summaries and provenance records. The full native source catalogues, serialized production models, complete prediction arrays, and original large execution caches remain in the project data archive specified by the frozen repository records. Reproduction of those analyses uses their original inputs and environment. The article's legacy benchmark and probability-diagnostic inputs retain the versioned locations and the portable copies supplied with v8.

## Figure inventory and original sources

All paths in the first column are relative to `figures/` in this v9 package. A “v8 archive” path means a path below `Photdis_AASTeX_v8/` inside the delivered `Photdis_AASTeX_v8_source.zip`.

| v9 figure | Included PDF | Original export or rendering source |
|---:|---|---|
| 1 | `catalogue_distance_layers.pdf` | Repository `figures/v3_final/F22_pdf_density.pdf` at `317d16f`; copied with a descriptive manuscript filename. |
| 2 | `broad_reference_validation.pdf` | V8 archive `figures/broad_reference_validation.pdf`; portable renderer `scripts/revision_figures/make_revision_figures.py`, function `broad_validation`. |
| 3 | `native_cmd_residuals.pdf` | V8 archive `figures/native_cmd_residuals.pdf`; portable renderer `scripts/native_cmd/make_native_cmd.py`. Its archived input snapshot is `f4dc28f57aec954644dcb4f0e76275292d01afc3`. |
| 4 | `cluster_native_cmd.pdf` | Repository `manifests/cluster_depth_20261120/figures/native_cmd_distance_residuals.pdf` at `317d16f`; copied with a descriptive manuscript filename. |
| 5 | `training_hess_v9.pdf` | Re-rendered here by `scripts/make_training_hess_v9.py` from the original two Hess panels in repository `scripts/science_closeout_figures.py::sequence` at `317d16f`. |
| 6 | `population_migration_specdis.pdf` | V8 archive `figures/population_migration_specdis.pdf`; portable renderer `scripts/revision_figures/make_revision_figures.py`. |
| 7 | `gd1_population_test.pdf` | V8 archive `figures/gd1_population_test.pdf`; portable renderer `scripts/revision_figures/make_revision_figures.py`, function `gd1`. |
| 8 | `QRF_complete_PDF_v8.pdf` | V8 archive `figures/QRF_complete_PDF_v8.pdf`; portable renderer `scripts/mechanisms_v8/make_figures.py`, with full example arrays and the original plotting functions under that bundle. Evidence snapshot `cb2ffcd`. |
| 9 | `halo_rgb_overview_v7.pdf` | V8 archive `figures/halo_rgb_overview_v7.pdf`; portable renderer `scripts/sky_v7/make_figures.py`. Sky evidence snapshot `205138774fb489c438146c5d2dc86184856a8c9b`. |
| 10 | `halo_physical_selected_v7.pdf` | V8 archive `figures/halo_physical_selected_v7.pdf`; the same sky renderer and snapshot as Figure 9. |
| 11 | `halo_rgb_within_bins_v7.pdf` | V8 archive `figures/halo_rgb_within_bins_v7.pdf`; the same sky renderer and snapshot as Figure 9. |

The three newly incorporated figures (1, 4, 5) and eight retained exports form the complete 11-figure article. Figures 1–7 are in the main text; Figures 8–11 are in the appendices.

### Numerical inputs for retained v8 figures

The following redraw inputs are in the v8 source archive, alongside their scripts:

- Broad-reference comparison: `scripts/revision_figures/source_data/all_reference_distance.csv` and `.npz`.
- Population migration: `scripts/revision_figures/source_data/population_distance_migration.csv`.
- GD-1: `scripts/revision_figures/source_data/gd1_hess_member_residuals.csv` and `.npz`.
- Native field CMD: `scripts/native_cmd/source_data/native_cmd_residuals.csv` and `.npz`.
- Full QRF example: `scripts/mechanisms_v8/source_data/`, with its `SOURCE_MANIFEST.json`, original code, full prediction/CDF arrays, reference profiles, and fixed example-selection definition.
- Sky figures: `scripts/sky_v7/source_data/`, with its `SOURCE_MANIFEST.json`, display grids, masks, channel boundaries, numerical arrays, and reference tracks.

Those archived inputs allow the retained graphical exports to be traced to their numerical definitions. The v9 compilation package carries the ready-to-use PDFs; it does not duplicate the complete older figure bundles.

## Revised training-Hess figure

`scripts/make_training_hess_v9.py` reads the locally included `training_hess.csv` and `sequence.csv`. It retains the original histogram coordinates, training-label counts, per-native-system logarithmic normalization, member-bin medians, and the condition `axis=Mr` with at least twenty members in a displayed bin. It preserves the original palette and Pal 5 typography. The new two-panel layout omits the original third summary panel and includes additional canvas padding for complete labels.

The separate two-color training-label and routed-leaf comparisons remain numerical evidence in the article. The displayed Hess diagrams are one-color projections. Per-system colorbars carry their original count limits.

Input hashes and the rendering definition are recorded in `notes/training_hess_v9_provenance.json`. Running the script regenerates PDF and PNG outputs and writes an updated provenance record beside them. The script performs no model fitting, catalogue query, member selection, or scientific remeasurement.

## Definitions preserved in the graphics

- Figure 1 uses predicted-median distance intervals 0–1, 1–5, 5–10, and 0–10 kpc. The combined displayed panel contains 31,466,411 sources; its definition differs from the complete 43,347,612-source PDF catalogue. Density is divided by the effective imaging area, subject to the archived minimum-area rule.
- Figure 4 displays full admitted cluster-member groups. The faint, matched, and strict-quality subsets used in numerical comparisons have their own sample sizes.
- Figure 6 precedes the application dwarf-score and predicted-distance cuts. The reference-layer denominator and unsupported-source column are retained.
- Figure 7 keeps the adopted GD-1 distance track and separate thin/cocoon member labels. The new manuscript's hard-bin and PDF-mass counts are evaluated on the fixed 259-member sample.
- Figures 9–11 use fixed-template CMD acceptance and the established trial-distance channel definitions. The overview uses B=5–10, G=10–20, and R=20–100 kpc. The scalar companion retains signed residuals. Each broad interval in Figure 11 has its own three equal-modulus subchannels. These display samples and their available imaging geometry have separate definitions from the quantitative distance catalogue.

## Article and release completion

`manuscript.tex` and `sections/` are the current article source. Author identities, affiliations, correspondence details, project acknowledgments, and the public full-catalogue release endpoint are author-finalization items. The source/evidence snapshot identifies this review edition; the public per-source data endpoint and release identifier identify the eventual catalogue release.
