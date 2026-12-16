# API

The commands of the two programs and the functions other code relies on. The code is a set of scripts, not an
installable package: there is no public Python API beyond what this page lists.

## Reduction driver (`code/reduction_pipeline/`)

Run each with the Eureka! environment's Python and `-E -s`, from this folder. `TARGET` is a table name in
`targets.toml`; `DETECTOR` is `nrs1` or `nrs2`.

| Command | What it does |
| --- | --- |
| `queue.sh` | Reduces every target in its `TARGETS` list, from download to pass bar. Run as the user unit `reductions` |
| `query_mast.py PROGRAM OBS OUTDIR {list,download} DETECTORS` | Lists or downloads the science `uncal` files of one observation and verifies their sizes. Exit code 3: the download stalled |
| `manifest.py MAST_TIMESERIES_CSV` | Writes `data/inhouse_reductions/manifest.csv`: every target with the proof that its visit holds the transit. Exits non-zero if a target fails |
| `reduce.py TARGET DETECTOR stage {1,2,3}` | Runs Eureka! Stage 1, 2 or 3 for one detector |
| `reduce.py TARGET DETECTOR s4 {sci,pub}` | Runs Stage 4 on the science bins or on the published bin edges |
| `reduce.py TARGET s5 {sci,pub}` | Runs the Stage 5 fit of every bin of every detector |
| `white_fit.py TARGET` | Fits each detector's white light curve and writes `TARGET/orbit.json` |
| `compare.py TARGET` | Writes `TARGET/spectrum/`, `compare.json` and `compare.png`. Exits non-zero if the pass bar fails |
| `prefetch_ld.py DIR GRID M_H TEFF LOGG MODE` | Downloads the ExoTiC-LD stellar grid and instrument throughput once, before Stage 4 needs them |

Functions of `reduce.py` that `white_fit.py`, `compare.py`, `manifest.py`, the tests and the spec builder use:

| Function or constant | Result |
| --- | --- |
| `load_targets()` | The parsed `targets.toml` |
| `load_settings(target, detector)` | One flat dictionary of settings: defaults, then the grating's detector defaults, then the target, then its detector table. Raises `KeyError` for an unknown target or detector |
| `detectors(target)` | The detector names of a target |
| `bin_edges(spec)` | Lower and upper bin edges in um, from a (centre, full width) text file, a published `.csv`, or `R100:lo:hi` |
| `write_bins(s, topdir, variant, masked)` | Writes the Stage 4 bin file. Drops a bin covered for under half its width; refuses overlapping or gapped science bins and a bin with every column masked |
| `static_dq_columns(calints, xwindow)` | Detector columns with a permanently flagged pixel within one row of the trace, and the column on each side |
| `stage3_is_current(run)`, `stage3_record(run)` | Whether a Stage 3 run folder is complete and of this revision; its saved record |
| `lc_file(topdir, det, variant)` | The newest Stage 4 light-curve file |
| `chain_over_tau(samples_file, nwalkers, nkept)` | Kept steps per autocorrelation time of a fit |
| `STAGE3_REVISION` | The revision of the Stage 1-3 recipe |

## Products of one target (`data/inhouse_reductions/<Planet>/`)

| File | Content |
| --- | --- |
| `spectrum/<grating>_<DET>_R100.csv` | The science spectrum: bin centre and edges (um), Rp/R* and its two errors |
| `orbit.json` | Each detector's white-light fit: mid-transit time, a/R*, inclination, Rp/R*, error multiplier, fitted steps, steps per autocorrelation time, priors; the tilt events and the result of the tilt screen |
| `compare.json` | Per detector: number of bins, offset (ppm), median residual (sigma), fraction beyond 2 sigma, error ratio, slope, pass or fail; with the criterion, the orbit used and the Stage 1-3 revision |
| `compare.png` | The two spectra and their residuals |
| `ecf/` | The control files as run |
| `stage_log.jsonl` | One line per step: wall time and disk use |

## Spec builder (`code/retrieval_spec_builder/`)

Run with the workspace Python, from this folder.

| Command | What it does |
| --- | --- |
| `build_survey.py [case ...]` | Builds the named cases, or all. Writes each case's spectra, chemistry configuration, atmosphere, UV file and run spec into `vulcan-retrieval`. A refused case is named with its reason |

| Module | Content |
| --- | --- |
| `planets.py` | The planet table: each case with its host, its products and whether it has a Mie cloud |
| `nominal.py` | `guillot(p_bar, g, teq)`: the starting temperature profile (K). `radius_1bar(r_mbar, mp_g, teq)`: the 1 bar radius (cm) from the transit radius at 1 mbar. `atm_text(g, teq)`: the atmosphere file |
| `uv.py` | `muscles_text(fits_path, teff)`: a MUSCLES spectrum as a stellar flux file, with a blackbody tail (`planck_tail`) |
| `spec_template.yaml` | The run spec that every case starts from |

## Records

- `records/reduction_recipe_notes/register/build_register.py`: rebuilds `choice_register.csv` and
  `docs/records/open_choices.md`. Run it with the Eureka! Python and the CRDS variables set.
- `records/reduction_checks/bowie_align_references/make_reference.py OUT_DIR WIDTH DEPTH_UNIT TABLE...`: writes
  the pass-bar reference tables of a BOWIE-ALIGN spectrum.
- Every other script under `records/` is a one-off check, kept as it ran.
