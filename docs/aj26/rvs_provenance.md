# Which metallicity entered the comparison?

The population labels use **raw DESI DR1 MWS RVS** atmospheric parameters. The distance product and atmospheric-label provenance are distinct. This sensitivity check changes only the grouping of dwarfs.

1. [Extraction](../../scripts/baseline_v1_4_extract.py#L65) reads RVTAB using [DESI_COLUMNS and the quality mask](../../src/photdis/spectroscopy.py#L84). The MWS iron v1.0 radial-velocity table supplies FEH, TEFF and LOGG together. Require primary, stellar Redrock classification, successful solution with zero warning, red S/N ≥10, 0 ≤ rotation <30 km/s, finite non-sentinel parameters, positive temperature and valid positive errors. The uncorrected registry retains missing values separately.
2. [Registries](../../scripts/unified_sample_references.py#L55) attach a unique primary RVS record by target and Gaia identity with a compatible unique-target fallback. The two distance VACs have distinct distance-quality tests. Both copy RVS labels. [Population assembly](../../scripts/unified_sample_training_pool.py#L84), [field validation](../../scripts/unified_sample_validation.py#L63) and [the final roster](../../scripts/science_closeout_20261208/prepare.py#L33) use the SpecDis-linked qualified atmosphere first and the SPDist-linked one second, independently of the distance used in a comparison. SPDist's internal SP input does not set this population cut.
3. [Recovery](../../scripts/aj26/extract.py) uses the accepted matches plus positionless Gaia-key supplement and source indices. [Replay](../../scripts/aj26/rvs.py) verifies identities, distance eligibility flags, all 85,693 abundance values including missingness and gravity classes. The two links return 42,753 and 45,612 quality labels including 39,889 shared, with no conflicting shared RVS row. No prior abundance correction appears on this path. The gravity bins are ≥4, [3.5,4), and <3.5. A dwarf with [Fe/H] < −1.5 is metal poor. Equality is ordinary.

## Alternative labels

The [MWS Known issues](https://data.desi.lbl.gov/doc/releases/dr1/vac/mws/) identify temperature-dependent biases. We verified and invoked [the DR1 correction](https://github.com/desimilkyway/dr1_vac_code/blob/10b6ab6f409397dde646184c42bc9dddfb452971/feh_correct.py) once on finite in-domain RVS values, pipeline RVS, release DR1. For 4200 ≤ Teff < 6600 K and 1.8 ≤ log g < 5.5 the function subtracts a quadratic in log10(Teff/5000)/0.1, switching coefficients at log g ≥4.3. Temperature and gravity failures yield NaN. FEH itself has no sentinel or infinity guard in the polynomial. Quality and finite-value checks precede the call. No clipping, extrapolation, SP polynomial or changes to distances.

|Reference|Supported dwarfs in domain / original|Original ordinary / poor retained (%)|Same stars raw (%)|Same stars corrected (%)|Change for poor (pp, paired 95%)|
|---|---:|---:|---:|---:|---:|
|SpecDis|1,878 / 3,926|80.14 / 36.91|72.65 / 38.67|71.10 / 41.97|+3.30 [−3.95, 9.78]|
|SPDist|2,538 / 3,495|78.12 / 30.11|69.70 / 30.83|67.85 / 32.98|+2.15 [−2.96, 6.47]|

The paired 18–20 sample in reserved regions loses 68 and 117 poor labels to ordinary and gains 7 and 8 in reverse, respectively. The retention contrast persists. Neither paired change for poor dwarfs resolves a nonzero shift. Restricting the calibration domain itself changes the sample substantially.

## Outward assignment

[Transfer](../../manifests/aj26/rvs_transfer.csv) uses the full historical evaluation footprint, all magnitudes, no width cut. Weight each channel's reference by its Gaussian probability below 2 kpc on the common scale. Average the 5–10 kpc PDF mass, with zero contribution from unsupported rows in the original denominator. The median restriction requires near probability strictly above 0.5. Cells use floor(2r) and floor(5(g−r)₀), at least five positive rows per group. Retain shared cells, then scale each group's weights to the smaller total in each cell. Regions resample the resulting fixed weights. The shared cell count refers to the final matching stage throughout a label set.

Original full ordinary / poor percentages are 0.551 / 4.621 and 0.490 / 2.909. Restricting to the calibration domain changes full poor/ordinary ratios from 8.39 and 5.93 to 4.57 and 3.43 before correction, then 3.22 and 3.06 after correction. Matched paired raw ratios 1.78 and 2.22 become 1.81 [0.85,3.45] and 2.13 [1.35,3.19]. Corrected matched percentages are 0.527 / 0.954 and 1.476 / 3.149. Overlapping cells change from 5 to 8 and 10 to 12 as the labels move. Only 1.32% and 2.40% of the corrected ordinary near weight remains after matching. Common input stars do not imply common matched populations. SpecDis includes unity. Neither contrast isolates a causal metallicity effect.
