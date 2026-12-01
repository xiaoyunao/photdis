# Photdis advisor comparison figures

These figures use the fixed review of the bounded (r<21) experiment.

| Figure | Vector PDF | Complete source data |
| --- | --- | --- |
| G1, four external cluster sequences | [PDF](G1_cluster_magnitude.pdf) | [Per-member predictions](G1_cluster_members.csv.gz), [0.25 mag trends](G1_cluster_trends.csv), [display limits and outside fractions](G1_plot_limits.csv) |
| G2, same Q12 sources and WISE colours | [PDF](G2_WISE_distance_comparison.pdf) | [Same-source results](G2_WISE_common_sources.csv.gz), [density grids](G2_WISE_plot_grid.npz) |

The PDF plots keep text, axes and overlays as vectors and rasterize only the density background. PNG copies use 300 dpi. G1 shares magnitude limits within each system. The displayed residual limits use the combined residual distribution and include the well-populated bin medians. The full member tables retain the distributions. G2 uses shared bin edges within each row and shared density normalization across the three models. The chosen-reference priority gives each source one reference outcome in the display.

The two large-form source CSVs are gzip-compressed here for transport. The original plain CSVs reside in `/pscratch/sd/y/yunao/photdis_pipeline/data/advisor_comparison_20261201/figures`. [Render receipt](figure_receipt.json) · [Packaged byte hashes](packaged_assets.json) · [Scientific interpretation](../../docs/advisor_comparison_20261201/scientific_summary.md)
