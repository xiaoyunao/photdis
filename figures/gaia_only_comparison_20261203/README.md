# Gaia-only comparison figures

The PDFs use vector text and axes. The matching PNGs are exported at 300 dpi. Run the commands from the repository root with the project's scientific Python environment.

```bash
PYTHONPATH=scripts/gaia_only_comparison_20261203:scripts/physical_priors_20261202:scripts:src:.deps \
  python scripts/gaia_only_comparison_20261203/plates.py \
  manifests/gaia_only_comparison_20261203 figures/gaia_only_comparison_20261203
```

**Training coverage and conditional luminosity.** The upper panels count sources in observed colour–magnitude and geometric absolute-magnitude bins. Orange contours enclose 50% and 90% of the 20σ population. The green boundary encloses bins with at least 50 optical 10σ sources where at least half have reliable W1. Lower panels condition on the indicated ranges in (g–r)₀ and (r–z)₀, in that order. Each luminosity distribution integrates to one over the full tabulated magnitude range, including tails outside the displayed window. [PDF](F1_Gaia_coverage_and_luminosity.pdf) · [Observed counts](../../manifests/gaia_only_comparison_20261203/cmd_coverage.csv.gz) · [Absolute-magnitude counts](../../manifests/gaia_only_comparison_20261203/absolute_cmd.csv.gz) · [Conditional luminosity](../../manifests/gaia_only_comparison_20261203/conditional_luminosity.csv.gz)

**Field distances.** Each column uses sources with a chosen reference and support in both models of the indicated pair. Density and lower residuals use the original design weights. The small panel beneath each distance comparison shares the reference-distance axis. Full-tail statistics and interval coverage use all common sources. [PDF](F2_Field_distance_comparisons.pdf) · [Density](../../manifests/gaia_only_comparison_20261203/fixed_review_fields_density.csv.gz) · [Residuals](../../manifests/gaia_only_comparison_20261203/fixed_review_fields_trend.csv.gz)

**Globular-cluster sequences.** The upper panels show median distance-modulus residuals and the central 68% range of the CM10 residuals. The lower panels show the weighted mean PDF mass within ±0.5 mag of the cluster modulus. The two empirical lines use the same supported members. Grey points extend C10 into bins with at least six C10 members and fewer than six common members. G, the population bridge, and K share the full physical member sample. The table also provides all five models on their common IDs. Table entries for each pair use their own common members and include the shared cluster distance-scale uncertainty. [PDF](F3_Cluster_distance_sequences.pdf) · [Sequence bins](../../manifests/gaia_only_comparison_20261203/fixed_review_clusters_sequence.csv.gz) · [Pairwise statistics](../../manifests/gaia_only_comparison_20261203/cluster_statistics.csv)
