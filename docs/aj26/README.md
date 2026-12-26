# AJ v8 measurement audit • 2026-12-26

[Editorial handoff](GPT_handoff.md) · [Table 7 and Figure 8](deep_labels.md) · [RVS](rvs_provenance.md) · [Credits](credits.md) · [All aggregates](../../manifests/aj26)

Base **719e79998a3cd149ba072382f34ae1d0dd439c8a**. The AJ25 tables and final production catalogue remain frozen. No manuscript, plotting, refit, survey sweep, new posterior or deletion. [Input digests and versions](../../manifests/aj26/inputs.json) distinguish public Git inputs, private cache hashes and upstream receipts. [SHA256SUMS](../../manifests/aj26/SHA256SUMS) binds all audit code and compact data. From repository root run

```sh
python scripts/aj26/qa.py
```

This offline check requires only numpy and pandas. It verifies hashes, shapes, denominator closure, published grid/scatter and mask counts, prior fractions, RVS tables and selection recomposition. It does not require individual measurements. [The locked design](../aj25/protocol.md) and [split](../../manifests/aj25/lock.json) are unchanged. The 384-row review and 36-row paired table reproduced byte for byte in a separate directory. The NPZ and QA CSV reproduced byte for byte in a second location.

## Data dictionary

All CSV files use decimal fractions except explicit percentage points (pp). Empty cells are unavailable or undefined. N counts rows, weight is the sum of design weights (after selection when relevant), ESS is squared weight sum over sum of squared weights. Magnitudes are AB, moduli in mag, distances in kpc. Common observed r bins include the lower and exclude the upper edge. DR11 PSF identity is checked before using frozen rosters. No non-PSF or missing-TYPE rows were admitted or encountered at these checks. Missing atmospheric labels are retained.

* **deep_grids.npz** contains only fields (ELAIS-N1, E-COSMOS), bands (g,r,z), mag_edges (241), delta_edges (101), direct uint32 [2,3,240,240], residual uint32 [2,3,240,100], n_valid int64 [2,3], nmad_faint float64 [2,3]. The last two image dimensions are x first and y second. Transpose once for pcolormesh. Both x axes run 14 to 26 in steps of 0.05 mag. Direct y uses the same edges and residual y runs −0.5 to 0.5 in steps of 0.01. NumPy histogram2d includes the last right edge. Counts are raw, with no smoothing or clipping.
* **deep_qa.csv** has one row per field, band and common-r bin plus all. p16, median, p84 and nmad refer to valid signed residuals before display cuts. max_dx and calibration_n refer to the field/band, repeated for convenience. kept + xlow + xhigh + ylow + yhigh = valid separately for each plane, testing x first. The first northern bin is empty. **deep_matches.csv** counts candidate edges and flag discrepancies. **deep_masks.csv** reports sequential losses in separate i and joint paths, each starting at selected. The i_clean_fail and i_bad_only columns partition i_bad. paired denotes common five-band usability with valid templates, before requiring compact morphology. other denotes a nonstellar template. eq1 is a separate flux comparison. See [exact masks](deep_labels.md).
* **prior_extremes.csv** uses n and weight for the named domain, event_n and event_weight for the subset, and both fractions. **prior_modes.csv** summarizes unweighted cross-source distributions, dropping undefined conditional medians. Suffix 0 is log g ≥4, 1 is <3.5, 2 is [3.5,4). Mode is the midpoint of the first highest-mass bin in modulus. Terminal mass adds the two outermost bins. Boundary mass adds the outer 0.5 mag on each side.
* **rvs_labels.csv** counts raw → corrected labels (1 means poor) on paired stars. Full and paired totals repeat across each 2×2 table. **rvs_retention.csv** gives eligible, supported PDF and width-selected denominators, weighted support, retention conditional on support, selected bias in modulus and fractional distance, robust fractional distance scatter, severe fraction and paired changes. **rvs_transfer.csv** gives poor and ordinary assignment rates, poor/ordinary ratios, support and overlap relative to the label group's original near-weight denominator. See [matching](rvs_provenance.md).
* **selection_by_class.csv** gives parent and selected counts, positive-weight errors, selected weights, retention, selected share, error rate, share of all errors and contribution to the total rate. partial counts positive fractional weights, fractional_n sums selection factors. **selection_decomposition.csv** is control minus width in pp, the opposite sign to AJ25 paired.csv. Each class contribution is defined directly from weighted errors even if a rate is undefined. Split terms are then blank. **credit_sources.json** pins HTML extracts, see [credits](credits.md).

## Statistical conventions

[Original selectors](../../scripts/aj25/rules.py), [region split and metrics](../../scripts/aj25/p0.py), [review](../../scripts/aj25/review.py). Reserve 43 of 85 historical regions after development on 42, seed 20261225. This is a test of the frozen rule on a previously studied frame. Use the original channel eligibility, design weights and zero-point offsets. Δμ = median predicted modulus minus common-scale reference. Severe means |Δμ| > 1, fractional distance residual = 10^(Δμ/5) − 1. Scatter = 1.4826 weighted MAD. Median uses stable order and midpoint cumulative weights, ordinary median for equal weights.

At 18 ≤ r < 20 among valid PDFs, width w = (d84 − d16)/(2d50) ≤ 0.20. Within each channel rank the whole bin by ascending r or descending minimum native optical S/N with stable ties. Keep a partial final weight to match the selected weight. Never re-rank by class or replicate. For control B and width W, f = class share and q = severe rate. Sum (fB−fW)(qB+qW)/2 for composition and (fB+fW)(qB−qW)/2 for within-class. Both recombine to QB−QW on every defined draw. Intervals (_lo, _hi) are 2.5 and 97.5 percentiles of 384 paired multinomial resamples of occupied sky regions with seed 20261225, only for ≥350 finite draws (_rep). Resample the entire supported review bin for label comparisons and the full eligible channel for transfer. The components are descriptive.

For the priors, [template weights](../../scripts/physical_priors_20261202/templates.py#L83) and [stored integrals](../../manifests/science_closeout_20261208/prior_integrals.json) fix the inputs. [The producer](../../scripts/science_closeout_20261208/physical_summary.py#L140) uses calibrated coverage weights divided by second-stage inclusion probability (sample seed 2026120804), reproduced from its saved weight column. For each of 1,024 PSFs, sum the first three thin/thick/halo channels as baseline, the next three for broader linear-age and metallicity weights proportional to grid-cell widths. The latter retains component alpha weights, IMF, binaries, spatial prescription and flux likelihood. The two other tests scale the baseline halo normalization 0.005 by 0.5 or 2. Normalize each scenario independently. No new flux evaluations. Use the 1,160 equal 0.025 mag bins from −2 to 27, linear interpolation on the edge CDF and conditional medians only for probability >10⁻¹². All masses finite and nonnegative, CDF totals one, positive finite scales. Producer's maximum stored baseline L1 comparison 4.30 × 10⁻¹⁴. Replayed medians, probabilities, conditional medians, far probability and both saved example PDFs agree. Neither example belongs to the extreme group. Phase labels in the original template library were collapsed before the stored gravity-by-distance arrays. No component attribution to specific evolutionary phases is possible from these kernels.

## Private replication

Resource inventory used allocation and quota reports, free space and queue status before extraction. Private limits, account and storage paths remain outside Git. Two short shared CPU allocations on one node at a time, two logical CPUs, elapsed 8m17s and 5m52s (14m09s total, 430.048 CPU seconds by accounting), no GPU. First timed out after RVS and ELAIS-N1. Stopped the second within budget after a sparse-read attempt failed to deliver E-COSMOS. No additional allocation. A pending header-only approach never started. The supplied extractor covers the successful subset only. It uses selected counterpart rows, checks source sizes and IDs against existing receipts and does not rehash whole imaging catalogues.

The following describes replication, not a request to submit further work. On an allocated CPU node with an existing private archive and new empty output directory, run `python scripts/aj26/extract.py "$DATA" "$OUT"`. Bind P to the private AJ25 root (data and reports/aj25), D to a private directory containing the two output NPZs and the original relative data subtrees for prior_integrals, prior_roster and deep candidate_matches. RVS inputs are pinned through [source](../../manifests/unified_sample_20261127/references/spectra_sources.json), [position](../../manifests/unified_sample_20261127/references/spectra_matches.json) and [Gaia supplement](../../manifests/unified_sample_20261127/references/positionless_gaia.json) receipts. Use a clean copy of the checkout for private regeneration. All scripts run locally below.

```sh
export P D PYTHONPATH=src
S=scripts/aj26
curl -fsSL https://raw.githubusercontent.com/desimilkyway/dr1_vac_code/10b6ab6f409397dde646184c42bc9dddfb452971/feh_correct.py -o "$D/feh_correct.py"
mkdir "$D/check"
python "$S/provenance.py"
python "$S/prepare_deep_grids.py" "$P/data" "$D/check/deep_grids.npz"
cmp "$D/check/deep_grids.npz" manifests/aj26/deep_grids.npz
cmp "$D/check/deep_qa.csv" manifests/aj26/deep_qa.csv
python "$S/deep_masks.py"
python "$S/prior.py"
python "$S/rvs.py"
python "$S/selection.py"
python "$S/replay.py"
python "$S/qa.py"
```

Compressed bytes can depend on the listed software versions. The immutable grid SHA and byte count are in the [handoff](GPT_handoff.md). Reproduction of private tables requires the protected inputs. The offline public QA does not certify data access or external accuracy.
