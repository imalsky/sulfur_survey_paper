# LC — Light Curve Analysis

This directory contains the pipeline configuration files, light curve fitting results, and compiled transit timing datasets.

---

## `data/` — Configuration Files

Per-target, per-observation configuration and auxiliary files for data reduction and light curve fitting.

```
data/
└── <planet>/
    └── <proposal>o<obs>-<instrument>/
        ├── S*.ecf              # Eureka! Stage configuration files
        ├── S*_fit_par_*.epf    # Eureka! fitting parameter files
        ├── run_DMS.py          # exoTEDRF reduction script (NIRISS only)
        ├── run_DMS.yaml        # exoTEDRF configuration (NIRISS only)
        └── transform.ipynb     # Data format conversion (NIRISS only)
```

- Raw spectroscopic data are first reduced with instrument-specific pipelines. The resulting white light curves are then fitted uniformly with `Eureka!` Stage 4–6.
- Configuration files for `Eureka!` are stored under every observation directory.
- NIRISS observations additionally contain `exoTEDRF` scripts and a conversion notebook, because the slitless disperser produces partially overlapping diffraction orders that require deblending before the uniform fitting stage.
- Note that `transform.ipynb` converts exoTEDRF Stage3 outputs into Eureka!-compatible format and requires pre-existing `pipeline_outputs_directory/Stage3/*.fits` files; it is not intended to be run standalone from this repository.

---

## `main/` — Results and Timing Data

### `main/JWST/` — JWST Light Curve Fitting Results

```
JWST/
└── <planet>/
    ├── time.csv
    ├── T-epoch.png
    ├── white_lightcurves_bin{50,100}.pdf
    ├── white_lightcurves_residuals_bin{50,100}.pdf
    ├── white_lightcurves_with_residuals_combined_bin{50,100}.pdf
    └── <proposal>o<obs>-<instrument>/
        ├── S5_emcee_fitparams_ch0.csv
        ├── S5_*_Meta_Save.dat
        ├── S5_*_Table_Save_ch0.txt
        ├── S5_*.log
        ├── S5_*.ecf / S5_fit_par_*.epf
        └── white_lightcurve_<ID>_bin50.pdf
```

| File | Description |
|------|-------------|
| `time.csv` | JWST transit mid-times, uncertainties, labels, and epochs for each target |
| `<obs>/S5_emcee_fitparams_ch0.csv` | MCMC posterior samples from the light curve fit |
| `<obs>/S5_*_Meta_Save.dat` | Fitting metadata output |
| `<obs>/S5_*_Table_Save_ch0.txt` | Light curve and best-fit model |

### `main/timings/` — Compiled Transit Timing Datasets

| File | Description |
|------|-------------|
| `<planet>.csv` | Timing dataset used in the analysis, combining all sources below. Overlapping epochs from different TESS sources have been removed. Columns: `T_mid`, `Uncertainty`, `Label`, `Reference`, `Must`, `Epoch`. |
| `<planet>0.csv` | Same dataset **before** removing overlapping TESS epochs. |

### Timing Data Sources (by Label)

The `timings/` CSVs combine transit times from the following sources, labeled as in the paper:

| Label | Source | File / Directory |
|-------|--------|------------------|
| JWST | This work | `main/JWST/` |
| HST-Ma | [Ma et al. (2025)](https://doi.org/10.3847/1538-3881/ada95d) | `main/hst-ma.txt` |
| TESS-Wang | [Wang et al. (2024)](https://doi.org/10.3847/1538-4365/ad0847) | `main/tess-wang.txt` (all targets combined) and `main/TESS/` (split by target) — **same dataset** |
| TESS-I&W | [Ivshina & Winn (2022)](https://doi.org/10.3847/1538-4365/ac545b) | `main/tess-I&W.csv` |

Additional literature timings (ground-based, Spitzer, etc.) are also included in the compiled `timings/` datasets.

### Other Files

| File | Description |
|------|-------------|
| `main/JWST/jwst.ipynb` | Notebook that extracts parameters from Eureka! fitting products and generates light curve plots |
| `main/JWST/jwst.csv` | JWST transit mid-times aggregated from all targets (machine-readable) |
| `main/JWST/jwst_time.csv` | JWST transit mid-times with asymmetric uncertainties and fit-result paths |
| `main/JWST/jwst_table.csv` | Master table of all JWST transit mid-times across the full sample |
| `main/JWST/table.ipynb` | Notebook that generates `jwst_table.csv` and LaTeX-formatted tables |
| `main/JWST/init.yaml` | Target configuration file (names, paths, periods) used by `jwst.ipynb` |
| `main/LC.ipynb` | Notebook that compiles and processes transit timings from all sources into `timings/` |
| `main/init.yaml` | Target configuration file (names, paths, periods, TESS data locations) used by `LC.ipynb` |
