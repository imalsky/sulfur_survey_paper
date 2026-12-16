# Settings

Where each setting is assigned. A setting has one home, and the code refuses to run when it is absent there. The
value of each reduction setting and its source are in `RECIPE_USED.md`.

## Reduction driver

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

## Spec builder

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

## Lint and size limits

`pyproject.toml` holds the Ruff and mypy settings, `.pre-commit-config.yaml` the hooks, and
`tools/check_size_limits.py` the size limits. In `records/`, rules whose fix would change code are off: those
scripts are kept as they ran, and only their layout, comments and docstrings are cleaned.
