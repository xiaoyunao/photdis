# Data products and reproducible entry points

The run root is `/pscratch/sd/y/yunao/photdis_pipeline/data/physical_priors_20261202/`. Input rosters, per-source PDFs and archives use NERSC scratch storage. The Git manifests carry compact tables, parameters and the frozen SHA-256 bindings.

| Path under run root | Contents |
|---|---|
| `templates/` | Two original passband archives, extracted nonrotating nodes and normalized single/binary population grids |
| `frames/` | Earlier survey-probability sample reconstructed from original partitions, plus the deep cross-matches with morphology statuses and calibration/evaluation flags |
| `rosters/<role>.npz` | Fixed LS identities, TYPE, photometry, directions, eligibility, original and additional selection probabilities, inverse weights, and reference fields when available |
| `predictions/<role>_<offset>.npz` | Up to 384 consecutive roster rows per file, common modulus bin edges, integrated PDF mass, quantiles, layer probabilities, branch priors/evidences/posteriors, misfit and boundary mass. A sibling JSON binds the file to its protocol |
| `source_diagnostics/<role>.npz` | Keyed compact G/H/K comparisons, G/H differences, colour, sky block, weights and unusual-object flags. The `models` vector gives the model axis |
| `tables/` | Statistical and plotting data copied to the repository. The Git copy also includes local figure and validation receipts |
| `optical_anchors.npz`, `<field>_calibration.npz` | Development-only anchors, individual residuals and identities |

In predictions, the quantile axis is 2.5%, 16%, 50%, 84%, 97.5%. Modulus is in magnitudes. Distance is `10**((mu-10)/5)` kpc. Shells are <2, 2–5, 5–10 and ≥10 kpc. Gravity columns are dwarf, giant, intermediate. Seven roles index separate evaluations. The general model axis is G, H, G with solar density, G with broad age/metallicity. Cluster roles append the K population with G space, then K. Boundary columns contain the first and last two bins. HSC predictive columns are log density in inverse nanomaggies, measured flux minus predictive mean, CDF at the observed flux, and the five quantiles in the order above. Model/held-band axes precede these columns. Signed fluxes enter wherever their measurement error and quality flag permit.

A one-source read on a compute node can use the recorded filename and row index.

```python
import numpy as np
from pathlib import Path

root = Path("/pscratch/sd/y/yunao/photdis_pipeline/data/physical_priors_20261202")
with np.load(root / "predictions/faint_000000.npz", allow_pickle=False) as stars:
    ls_id = stars["ls_id"][0]
    mu = stars["mu"][0, 0]  # G
    d16, d50, d84 = 10 ** ((mu[[1, 2, 3]] - 10) / 5)
    p_near = stars["shells"][0, 0, 0]
```

The compute entry point is `scripts/physical_priors_20261202/run.sh` in the isolated remote code directory. It uses the frozen publication checkout for the empirical cache readers and stats. To reproduce the keyed comparisons from the immutable predictions, run `bash run.sh results.py <role>` on an allocated node, with the tracked `manifests/photdis_final_v2/branches/white_dwarf_crossmatch.csv` available beside `audit.py`. After all roles finish, `bash run.sh results.py combine` assembles the compact outputs. The selection summary and plates read the compact Git copy and render with the established Photdis figure style. The whole science package can be inspected without regenerating the PDFs.

The theoretical luminosity table groups physical weights by evolutionary code, primary gravity, binary status, colour and absolute magnitude. The table of observed luminosities instead mixes real faint sources after conditioning on their grz photometry, direction and survey weights. An empty colour cell has no support. Phase codes −1, 0, 2, 3, 4, 5, 6 and 9 denote pre-main-sequence, main-sequence, red-giant, core-helium-burning, early AGB, thermal-pulsing AGB, post-AGB and Wolf–Rayet models. The additional −9 code in the files stays unclassified. The turnoff/subgiant region is represented along the stellar sequences and can also be examined using gravity. [MIST tables](https://mist.science/README_tables.pdf)

## Figure data and display conventions

P1 uses the three fixed boxes in intrinsic colour, quarter-magnitude LF cells and separate SpecDis/Gaia measurement-error intervals. Each LF includes all represented luminosities in its normalization. P2 uses the C residual density as background and weighted per-magnitude medians for C, CM, G and K. The shaded K band spans the 16th–84th percentiles within each bin. Insets resolve the 20–21 mag residual trends while the main axes span all populated-bin medians. Each lower strip shows the median probability within ±0.5 mag of the cluster distance. P3 uses the directly measured optical magnitude and the signed G/H difference above the two held-band residuals. The latter divide observed-minus-predicted flux by the reported HSC measurement error. The mixture-scored intervals also incorporate model dispersion. Background densities for the residuals use G. Each plate shares the density scale within that plate. Display limits and weighted fractions outside them are written to display_windows.csv. The full tables retain the tails and the empirical photometric weights.

The raw quadrature uses a relative Δχ² cutoff of 380. When a branch has exactly zero numerical mass, the raw log-evidence serialization floors its logarithm at the smallest normal double. Use the branch probability to identify these entries and treat the log evidence there as a numerical upper-limit convention. The log-odds equality is checked only where both branches have resolved positive mass.
