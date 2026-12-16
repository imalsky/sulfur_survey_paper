# The code

How the code is built (Architecture), its commands and functions (API), and where each setting is assigned (Settings). The rules of the survey (the method) are in `methods.md`; every reduction setting with its source is in `RECIPE_USED.md` beside this page.

## Architecture

How the code is built. The rules it applies are in `methods.md`; each setting and its source is in
`RECIPE_USED.md`; where a setting is assigned is under "Settings" below.

### Two programs

1. `code/reduction_pipeline/`: from the raw files of one JWST transit visit to a spectrum with a pass or fail
   against a published spectrum of the same visit. It wraps Eureka! Stages 1-5.
2. `code/retrieval_spec_builder/`: from the accepted spectra to the retrieval inputs of each planet, written into
   the `vulcan-retrieval` repository.

Nothing in `code/` imports from `records/` or `scratch/`. The builder imports one thing from the driver: its
`STAGE3_REVISION`, to refuse a spectrum made by an older recipe.

### The reduction of one visit

`queue.sh` runs these steps for each target, in order. Each step is one process of `reduce.py`, `white_fit.py` or
`compare.py`, and reads the newest output folder of the step before it.

1. Download the raw `uncal` files from MAST (`query_mast.py`) and verify their sizes.
2. Stages 1-3 for each detector (`reduce.py TARGET DET stage N`): detector processing, calibration, extraction.
   - Two repairs of Eureka! 1.4 are applied in memory before Stage 3 (the gain-map cut and the median-frame
     clip). `reduce.py` refuses any other Eureka! release.
   - After Stage 2 the driver lists the detector columns with a permanently flagged pixel on the trace, and the
     column on each side. Stage 4 masks them.
   - Stage 3 writes a marker and its revision. The raw files and Stage 1-2 output are then deleted.
3. Stage 4 twice for each detector (`s4 sci`, `s4 pub`): light curves on the science bins and on the published
   bin edges.
4. The white-light fit of each detector (`white_fit.py`): it writes `orbit.json`. Two screens stop the target on
   a flux step that `targets.toml` does not list.
5. Stage 5 twice (`s5 sci`, `s5 pub`): one fit per bin with the orbit held at that detector's white-light
   values. The bins are split over a fixed number of processes with fixed seeds.
6. `compare.py`: writes the science spectrum, compares the fit on the published bins with the published table,
   and writes `compare.json` and `compare.png`. It exits non-zero when the pass bar fails.

A target that fails a step gets a `.failed` marker and the queue moves on. A target whose Stage 3 output is kept
at the current revision starts again at step 3; products of the earlier pass are moved aside first.

### Control files

`templates/S1.ecf` to `S5.ecf` and `S5.epf` are Eureka! control files with `$name` placeholders. `reduce.py`
fills them from `targets.toml` for one target and detector (`load_settings`, `render`). A placeholder with no
value is an error. The filled files are saved under the planet's `ecf/` folder, so each product has the exact
control files that made it.

### Guards on stale products

- `STAGE3_REVISION` (in `reduce.py`) is raised with every change to Stages 1-3. Stage 3 output of another
  revision is refused.
- `compare.py` refuses light curves older than the newest Stage 3 run, and an `orbit.json` older than the light
  curves. `compare.json` records the revision.
- The spec builder refuses a spectrum whose `compare.json` is missing, failed, or of another revision.

### The spec builder

`build_survey.py` reads the planet table (`planets.py`), the system parameters under
`records/planet_parameters/`, the in-house spectra and the published spectra. For each case it writes the
product spectra, the chemistry configuration, the starting atmosphere (`nominal.py`), the stellar UV file
(`uv.py`) and the run spec from `spec_template.yaml`. Where two modes overlap in wavelength, the mode with the
smaller error per unit wavelength keeps the range (`overlap_rule`). A case that fails a check is refused by name
and nothing is written for it.

### Records

`records/` holds one-off scripts beside the table or log each one wrote. They are evidence, not part of the
programs: most cannot be rerun, because their inputs were temporary. The choice register
(`records/reduction_recipe_notes/register/`) is built by `build_register.py` from every key of the control-file
templates and of Eureka!'s own defaults; it writes `docs/records/open_choices.md`.

## API

The commands of the two programs and the functions other code relies on. The code is a set of scripts, not an
installable package: there is no public Python API beyond what this page lists.

### Reduction driver (`code/reduction_pipeline/`)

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

### Products of one target (`data/inhouse_reductions/<Planet>/`)

| File | Content |
| --- | --- |
| `spectrum/<grating>_<DET>_R100.csv` | The science spectrum: bin centre and edges (um), Rp/R* and its two errors |
| `orbit.json` | Each detector's white-light fit: mid-transit time, a/R*, inclination, Rp/R*, error multiplier, fitted steps, steps per autocorrelation time, priors; the tilt events and the result of the tilt screen |
| `compare.json` | Per detector: number of bins, offset (ppm), median residual (sigma), fraction beyond 2 sigma, error ratio, slope, pass or fail; with the criterion, the orbit used and the Stage 1-3 revision |
| `compare.png` | The two spectra and their residuals |
| `ecf/` | The control files as run |
| `stage_log.jsonl` | One line per step: wall time and disk use |

### Spec builder (`code/retrieval_spec_builder/`)

Run with the workspace Python, from this folder.

| Command | What it does |
| --- | --- |
| `build_survey.py [case ...]` | Builds the named cases, or all. Writes each case's spectra, chemistry configuration, atmosphere, UV file and run spec into `vulcan-retrieval`. A refused case is named with its reason |

| Module | Content |
| --- | --- |
| `planets.py` | The planet table: each case with its host, its products and whether it has a Mie cloud |
| `nominal.py` | `radius_1bar(r_mbar, mp_g, teq)`: the 1 bar radius (cm) from the transit radius at 1 mbar. `atm_text(g, teq)`: the atmosphere file |
| `uv.py` | `muscles_text(fits_path, teff)`: a MUSCLES spectrum as a stellar flux file, with a blackbody tail |
| `spec_template.yaml` | The run spec that every case starts from |

### Records

- `records/reduction_recipe_notes/register/build_register.py`: rebuilds `choice_register.csv` and
  `docs/records/open_choices.md`. Run it with the Eureka! Python and the CRDS variables set.
- `records/reduction_checks/bowie_align_references/make_reference.py OUT_DIR WIDTH DEPTH_UNIT TABLE...`: writes
  the pass-bar reference tables of a BOWIE-ALIGN spectrum.
- Every other script under `records/` is a one-off check, kept as it ran.

## Settings

Where each setting is assigned. A setting has one home, and the code refuses to run when it is absent there. The
value of each reduction setting and its source are in `RECIPE_USED.md`.

### Reduction driver

| Where | What is set there |
| --- | --- |
| `code/reduction_pipeline/targets.toml`, `[defaults]` | For every target: the raw-file folder, CPUs per step (`ncpu`), the ExoTiC-LD folder, walkers, steps and burn-in, the orbit prior bounds, the check on the white-light Rp/R* |
| `targets.toml`, `[defaults.<grating>.<detector>]` | Per grating and detector: the extraction windows (`xwindow`, `ywindow`), the background half-width, the Stage 1 column limit (`ignore_low`), the science bins (`sci_bins`) |
| `targets.toml`, `[<Planet>]` | Per visit: program and observation, grating, ephemeris, duration, a/R*, inclination, Rp/R*, the star's Teff, log g and [Fe/H], tilt events with their source, the label of the published spectrum |
| `targets.toml`, `[<Planet>.<detector>]` | The published table the pass bar compares with (`pub_file`) |
| `targets.toml`, `[[excluded]]` | Visits checked and not reduced, with the reason |
| `templates/S1.ecf` to `S5.ecf`, `S5.epf` | Every Eureka! setting that is the same for all visits. A `$name` is filled from `targets.toml` |
| `reduce.py`, constants at the top | `STAGE3_REVISION`, the bin coverage limit, the chain-length floor, the number of Stage 5 processes, the static-flag rule, the Eureka! release the repairs are written for |
| `white_fit.py`, constants at the top | The seed, the two screen limits and their window, the prior-edge check |
| `compare.py`, constants at the top | The pass bar: median residual below 0.5 sigma, under 5 % of bins beyond 2 sigma, error ratio inside 0.7 to 1.4 |
| `query_mast.py`, constants at the top | Parallel downloads, the stall limit, the smallest science file |
| `queue.sh`, variables at the top | The target list and its order (`TARGETS`), the CPU set of each lane (`LANES`), the download CPUs, thread counts, the free-disk limits, download retries and timeouts, the CRDS cache and context, the Python to use |

Rules:

- `load_settings` merges the tables in the order above, the later one winning. A missing key is an error at the
  first step that needs it: `string.Template.substitute` raises on a placeholder with no value.
- A setting that differs between visits must come from that visit's paper and carries its source in
  `targets.toml` (tilt events) or in `RECIPE_USED.md`.
- Before a queue start, set `LANES`, `DL_CPUS` and the thread counts in `queue.sh`, and `ncpu` in `targets.toml`,
  inside the free CPUs.
- A change to a Stage 1-3 setting raises `STAGE3_REVISION`.

Paths that depend on the machine: the paper folder, the Eureka! Python and the CRDS cache in `queue.sh`; the
ExoTiC-LD folder in `targets.toml`. `reduce.py` itself finds its folders from its own location.

### Spec builder

| Where | What is set there |
| --- | --- |
| `code/retrieval_spec_builder/planets.py` | The sample: each case, its host, its products and their source files, and the Mie cloud for cases with MIRI |
| `spec_template.yaml` | The run spec common to every case: the runtime, sampler and model settings. The builder sets each case's own lines |
| `build_survey.py`, constants at the top | Physical constants, the outlier listing rule, the lowest wavenumber of the opacity grid with and without MIRI, the prior range on the irradiation temperature |
| `nominal.py`, constants at the top | The starting profile: infrared opacity, opacity ratio, internal temperature, mean molecular weight, eddy diffusion, the pressure grid |
| `uv.py`, constants at the top | The blackbody tail added to a MUSCLES spectrum |
| `records/planet_parameters/` | The system and stellar numbers the builder reads |

The builder writes into the `vulcan-retrieval` checkout beside this folder. The retrieval's own settings (the
sampler, the forward model, the checks at the end of a run) are documented in that repository.

### Lint and size limits

`pyproject.toml` holds the Ruff and mypy settings, `.pre-commit-config.yaml` the hooks, and
`tools/check_size_limits.py` the size limits. In `records/`, rules whose fix would change code are off: those
scripts are kept as they ran, and only their layout, comments and docstrings are cleaned.
