# JWST sulfur survey

The working folder of a survey of sulfur in exoplanet atmospheres with JWST transit spectra. It holds the planet
selection, the in-house reductions of the JWST visits with their checks, and the builder of the retrieval inputs.
The retrievals themselves run in the `vulcan-retrieval` repository, on `vulcan3` and `vulcan-forward`.

The goal and what counts as success are in `oracle.md`. The rules of the survey are in `methods.md`.

## Layout

| Path | What it is |
| --- | --- |
| `code/reduction_pipeline/` | The reduction driver: Eureka! Stages 1-5, the white-light fit, the pass bar, the queue |
| `code/retrieval_spec_builder/` | Builds each planet's retrieval inputs into `vulcan-retrieval` |
| `data/inhouse_reductions/` | One folder per planet: spectrum, orbit, comparison with the published spectrum |
| `data/published_spectra/` | Published spectra and the pass-bar reference tables |
| `records/` | How each choice was made: a script beside the table or log it wrote |
| `code/docs/` | The pages on the code: how it is built, and every reduction setting with its source |
| `docs/` | Errors found, result tables and source notes (`records/`), outside reviews (`reviews/`) |
| `tools/` | The size-limit check used by pre-commit |

## Documents

- `methods.md`: the rules. `extensive_methods.md`: the numbers and sources behind them.
- `code/docs/RECIPE_USED.md`: every reduction setting with its source.
- `docs/errors_found.md`: errors found in published reductions, in Eureka! and in this work.
- `code/docs/code.md`: how the code is built, its commands, its settings.
- `docs/records/`: result tables (`reduction_check_results.md` first). `docs/reviews/`: outside reviews.
- `notes.md`: the methods tried. `todo.md`: open work.

## Requirements

This folder is not an installable package. It runs inside the workspace it belongs to:

- the Eureka! environment (Eureka! 1.4, jwst 2.0.1, Python 3.12) for the reductions;
- the workspace `.venv` for the spec builder, with a `vulcan-retrieval` checkout beside this folder;
- a CRDS cache, and the ExoTiC-LD grids under `data/reduction_reference_files/`.

The paths of these are set in `code/reduction_pipeline/queue.sh` and `targets.toml` (`code/docs/code.md`).

## Quickstart

Run the tests of the two code folders:

```
cd code/reduction_pipeline
MPLBACKEND=Agg <eureka python> -E -s -m pytest -q -p no:cacheprovider

cd code/retrieval_spec_builder
<workspace python> -m pytest -q -p no:cacheprovider tests
```

Reduce the visits listed in `queue.sh` (`TARGETS`), as a systemd user unit:

```
systemd-run --user --collect --unit=reductions --working-directory=<this folder>/code/reduction_pipeline \
  -E TMPDIR=<temporary folder> /bin/bash <this folder>/code/reduction_pipeline/queue.sh
```

Status lines go to `data/inhouse_reductions/queue/queue.log`. A visit ends with `compare.json`, which holds its
pass or fail against the published spectrum. Build the retrieval inputs of the accepted planets:

```
cd code/retrieval_spec_builder
<workspace python> build_survey.py [case ...]
```

`CLAUDE.md` has the exact commands for this machine and the rules for running the queue.
