# Photdis DR11 unified catalogue

The frozen catalogue covers 293,399,980 unique PSF point sources in the available Legacy Surveys DR11.0 (grz) footprint with (0leq E(B-V)_{
m SFD}<0.1) and common-system observed (r<23). The 1,730 nonempty files are grouped by native imaging system and RA–Dec sweep. Of these sources, 271,296,776 have a numerical distance PDF. [Scientific release](../docs/unified_sample_20261127/README.md) · [Frozen delivery receipt](../manifests/unified_sample_20261127/delivery/complete.json)

| Product | Perlmutter path under /pscratch/sd/y/yunao/photdis_pipeline/data | Files | Bytes |
| --- | --- | ---: | ---: |
| FITS distance and observational summaries | `20261130/` | 1,730 | 58,707,348,480 |
| Per-source observations, moments and full PDFs | `unified_sample_20261127/` | 5,190 NPZ files and 1,730 shard receipts | 530,404,453,022 |
| Equatorial HEALPix aggregation | `unified_sample_20261127/delivery/catalogue_sky.npz` | 1 | 14,157,468 |

The [fields and numerical conventions](FIELDS.md) cover the detailed states, units, PDF layout and identifiers. The FITS extension is `PHOTDIS`. [FITS quickstart](../docs/unified_sample_20261127/distance_fits_20261130.md)

The [consolidated file index](catalogue_file_index.csv) resides at `/pscratch/sd/y/yunao/photdis_pipeline/data/publication_closeout_unified/catalogue_file_index.csv`. It includes sizes, counts and the registered SHA-256 or FITS checksum for each relative path. The NPZ hashes come from frozen receipts. The FITS checksums were read from the headers after the earlier full writer/readback validation. The NPZ files are NumPy ZIP archives with uncompressed array entries. Readers need NumPy for these files or a FITS reader such as fitsio for the compact product. [Production partition index](../manifests/unified_sample_20261127/delivery/partition_index.csv)

## Real sample

The fixture is a small excerpt of the current catalogue with source IDs, values and original row numbers preserved. The fixed rule takes up to three sources with the smallest integer LS ID within each north/south, bright/faint and state combination in the two named sweeps. The bright southern state-0 combination had one available source. The fixture contains 34 sources, including 10 without a PDF and 12 in each PDF state. A NumPy-only reader recovered all matching results from the full and miniature stores. The largest reconstruction differences were (1.08	imes10^{-6}) mag in quantiles and (2.42	imes10^{-7}) in distance-layer probability. [Draw ledger](example_selection.csv) · [34 sample readbacks](example_readback.json) · [Verification](interface_verification.json)

From this directory:

```sh
python3 read_source.py example PARTITION LS_ID --window 5 10
```

Choose `PARTITION` and the exact decimal `LS_ID` from the readback file. Replace `example` with the full NPZ root when on Perlmutter. The output renders integer identifiers as decimal strings so that JSON software using binary64 cannot round them.

## Empirical validation and distribution

[Validation domains](validation_domains.csv) preserves the reference and cohort filters, denominators, population strata and measurement definitions. SpecDis and SPDist may overlap. The photometric sample, supported-PDF subset, independently typed spectroscopic subsets and external system memberships have distinct denominators. The dispersion of spectroscopically classified dwarfs applies to the stated reference intersections. The HSC signed-parallax score assesses cohort-scale agreement. GD-1 uses an external track-window comparison. Population response estimates condition on the frozen reference populations and scenario weights, whose ancillary migration tables retain the missing-PDF fraction and the shared zero-point sensitivities. [Migration definitions and results](../docs/photdis_final_v2/README.md)

The staged choices for formal distribution are a shallow FITS release at 58.71 GB or a full NPZ release at 530.42 GB including the map. The readback fixture, field dictionary and validation table accompany either bundle. A public host, release-level data license and persistent identifier require author selection. The unchanged survey-origin terms remain relevant. The old v9 archive is a historical product with its own schema. [Legacy Surveys DR11 data access](https://www.legacysurvey.org/dr11/access/) · [Historical v9 archive](../publication_closeout_v9/README.md)
