# Unified DR11 field dictionary

The native optical filter order is (g,r,z). North and south share the sample-quality cuts. Overlap selection uses the frozen native-system ownership rules. Photdis converts north to the DECam-equivalent photometric system after the native SFD transmission correction. Common observed (r) restores the source's native-band extinction to common dereddened (r). [Selection receipt](../manifests/unified_sample_20261127/sample/complete.json) · [Band transformation](../manifests/unified_sample_20261127/calibration/fit/complete.json) · [Reference-scale offsets](../manifests/unified_sample_20261127/training/scales.json)

| File and fields | Units and meaning |
| --- | --- |
| All source files `ls_id`, `TYPE` | Signed 64-bit Legacy key `(RELEASE<<40) \| (BRICKID<<20) \| OBJID`; shape code `PSF`. |
| `sources`, `states` `source_id` | Signed 64-bit native Gaia DR3 identifier, with 0 for absent. Production's internal identity uses the Gaia ID when positive and the negative LS key otherwise. |
| `sources` `RA DEC l b` | Degrees. Native Legacy equatorial J2000 coordinate convention and Galactic longitude and latitude. The export carries the original position and no uniform per-source observing epoch column. |
| `sources` `north geometric_north row` | Actual native imaging system, positional geometric north flag, zero-based FITS table row in the original native sweep. |
| `sources` `EBV MASKBITS mw_transmission` | E(B−V) in mag, native DR11 mask bits, dimensionless SFD transmission. |
| `sources` `flux flux_ivar` | Observed AB nanomaggies and inverse variance in nanomaggy(^{-2}). Dereddened flux equals flux divided by transmission. |
| `sources` `nobs psfdepth fracmasked fracin fracflux` | Number of observations, PSF depth inverse variance, masked / enclosed / neighboring flux fractions. |
| `sources` `common_mag0 native_observed_r common_observed_r` | Dereddened common AB magnitudes, native observed (r), and common-system observed (r), respectively. |
| `sources` `sky_block sky_role` | Equatorial NESTED HEALPix (N_{side}=8) block and initial role (0 calibration, 1 training, 2 model selection, 3 final review). |
| `states` `reference_role` | The same role codes and 4 for a recorded external cluster, structure or deep-field reservation. Roles and actual membership of a fit are separate fields or lookups. |
| `states` `state` | 0 no numerical model support; 1 supported PDF; 2 supported PDF with distinct reported modes. |
| `states` `mu_quantiles` | Distance-modulus quantiles at probabilities .025, .16, .50, .84, .975, in mag. Convert with (d=10^{(\mu-10)/5}\) kpc. NaN for state 0. |
| `states` `hard_layer layer_probs` | The median-distance layer and the probabilities over edges 0, 0.5, 1, 2, 5, 10, 20, 50 kpc and infinity. State 0 has a layer of −1 and NaN probabilities. |
| `states` `rejected_flux_draws` | Draws with nonpositive perturbed optical flux among 128 joint draws, meaningful on PDF rows. |
| `histograms` `row ls_id TYPE` | Zero-based row in this production shard's `sources` and `states` files, exact source key and PSF type. Only supported PDF rows appear. |
| `histograms` `mu_left mass bin_width n_bins` | Left edge in mag per source; float32 bin probability masses; scalar 0.1 mag and 410 bins. |

Build edges from `float(mu_left) + bin_width * arange(n_bins+1)`. A bin has constant density equal to its mass divided by width. Add the masses in float64, normalize the final CDF to one and interpolate it linearly. Distance-window probability is the difference of the CDF at the corresponding moduli. The FITS errors are the central 68% interval summaries ((d_{84}-d_{16})/2), (d_{50}-d_{16}), and (d_{84}-d_{50}), all in kpc. Follow the main scientific validation for empirical performance. [FITS columns](../docs/unified_sample_20261127/distance_fits_20261130.md) · [DR11 catalog fields](https://www.legacysurvey.org/dr11/catalogs/)
