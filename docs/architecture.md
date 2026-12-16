# Architecture

How the code is built. The rules it applies are in `methods.md`; each setting and its source is in
`RECIPE_USED.md`; where a setting is assigned is in `settings.md`.

## Two programs

1. `code/reduction_pipeline/`: from the raw files of one JWST transit visit to a spectrum with a pass or fail
   against a published spectrum of the same visit. It wraps Eureka! Stages 1-5.
2. `code/retrieval_spec_builder/`: from the accepted spectra to the retrieval inputs of each planet, written into
   the `vulcan-retrieval` repository.

Nothing in `code/` imports from `records/` or `scratch/`. The builder imports one thing from the driver: its
`STAGE3_REVISION`, to refuse a spectrum made by an older recipe.

## The reduction of one visit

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

## Control files

`templates/S1.ecf` to `S5.ecf` and `S5.epf` are Eureka! control files with `$name` placeholders. `reduce.py`
fills them from `targets.toml` for one target and detector (`load_settings`, `render`). A placeholder with no
value is an error. The filled files are saved under the planet's `ecf/` folder, so each product has the exact
control files that made it.

## Guards on stale products

- `STAGE3_REVISION` (in `reduce.py`) is raised with every change to Stages 1-3. Stage 3 output of another
  revision is refused.
- `compare.py` refuses light curves older than the newest Stage 3 run, and an `orbit.json` older than the light
  curves. `compare.json` records the revision.
- The spec builder refuses a spectrum whose `compare.json` is missing, failed, or of another revision.

## The spec builder

`build_survey.py` reads the planet table (`planets.py`), the system parameters under
`records/planet_parameters/`, the in-house spectra and the published spectra. For each case it writes the
product spectra, the chemistry configuration, the starting atmosphere (`nominal.py`), the stellar UV file
(`uv.py`) and the run spec from `spec_template.yaml`. Where two modes overlap in wavelength, the mode with the
smaller error per unit wavelength keeps the range (`overlap_rule`). A case that fails a check is refused by name
and nothing is written for it.

## Records

`records/` holds one-off scripts beside the table or log each one wrote. They are evidence, not part of the
programs: most cannot be rerun, because their inputs were temporary. The choice register
(`records/reduction_recipe_notes/register/`) is built by `build_register.py` from every key of the control-file
templates and of Eureka!'s own defaults; it writes `docs/records/open_choices.md`.
