# CLAUDE.md: the JWST sulfur survey paper folder

The survey's planet selection, in-house JWST reductions, checks and retrieval spec builder. The workspace root
`CLAUDE.md` holds the shared rules; this file adds what is particular to this folder. It is a git repository
(public, `imalsky/sulfur_survey_paper`), on `main`.

## Docs

This is a paper project. It keeps six Markdown files, all at the top of the folder, and no others (the
maintainer's rule):

- `oracle.md`: the goal and what success and failure are. Only the maintainer changes it.
- `methods.md`: the main choices and why, in plain words for a reader who does not know the code, in at most 5000 words besides
  its section "Corrections for each planet", a numbered plain-language list of what each planet needed (the maintainer's choice). File names, code
  options, the details of exceptions for one visit and long reasons go in `extensive_methods.md`. A changed rule is edited in place, in the same commit as
  the change. It holds no status list: open work is in `todo.md`.
- `extensive_methods.md`: the smaller rules, and the numbers, sources and single-visit notes behind each rule,
  under the same headings. Its section "Reduction settings and their sources" lists every reduction setting with
  its source and must match the code in `code/reduction_pipeline/`. "What the papers on each planet did" holds
  the literature facts a choice rests on. A new measurement or note goes here, never into `methods.md`.
- `errors_found.md`: errors the survey has caught in published work, and nothing else: papers, their data products,
  and public software and archives (the maintainer's rule). None of our own errors, bugs, repairs or corrections go
  here, not even as a sentence inside an entry and with no "Ours:" line, and
  neither does what a published error does to our spectra or how the driver avoids it. An entry names the paper, record or code, says what is wrong, gives the
  evidence and its size, and says whether it changes a published result. It is added only when the error is demonstrated: a mismatch
  with no shown cause is left out, and so is an error in public software or a record whose only effect was on our own
  reductions and which the driver repairs or avoids.
- Our own bugs, once fixed, get no record (the maintainer's rule).
- `todo.md`: open work and the decisions waiting for the maintainer, as a short numbered list (one to three lines
  an item).
- `CLAUDE.md`: this file.

This folder has no `notes.md`. The private notes are the one `notes.md` in the workspace root, outside every repository
(the maintainer's rule). Search them before trying a method, and write there
what has no place in the pages above. Never commit, copy, quote or describe them here: a public page points at a file under `records/`, or states the fact.

Rules:

- Nothing is added to `todo.md` unless the maintainer asks for that specific item: no new item, and no new work
  added to an existing one. An open finding is reported to the maintainer. Closing or
  correcting an item is fine.
- Create no other Markdown file: no `README.md`, no `docs/` folder, no page in `code/`, `data/` or `records/`.
  New content goes into one of the six. This replaces the workspace and global rules on README and `docs/`
  for this folder. The session-start check flags the layout; the maintainer decided to leave the check as it is.
- A script writes a table (CSV) or a log, never Markdown.
- An outside review is not saved as a page. Each finding gets a verdict (real, settled,
  wrong or open) and what was done.
- The pages removed under this rule are in git history: `git show 580ea58^:<old path>` (`docs/records/`,
  `docs/reviews/`, `code/docs/`, `README.md`).
- Every Markdown file is in git and pushed, `todo.md` included: here this replaces the workspace rule that
  `todo.md` is a local file. A changed `.md` file is committed and pushed in the same pass.
- The only other Markdown files are readme files that came inside a third-party download or clone (under
  `records/reduction_recipe_notes/public_control_files/`, `records/planet_parameters/downloads/`,
  `records/published_spectra/raw/`) and throwaway files in `scratch/`. They are data.
- A result or decision is written for public reading: no personal names except cited authors, no machine paths
  outside this workspace, no chat quotes.

## Where things are

Four top folders: `code/` is what runs, `data/` is what the paper uses, `records/` is the checks and how each choice
was made (a script beside the table or log it wrote), `paper_figures/` is the figures of the paper.

Keep `data/` to the survey's planets: our own reductions of their transits, what those reductions read, and results from their
final fits. Published spectra, planets not in the survey, eclipses, fake planets and test reductions go in `records/`.

| Path | What it is |
| --- | --- |
| `code/reduction_pipeline/` | The reduction code: `run_queue.py` (the run), `make_room.py` (how the run gives way to other users), `trial_check.py` (the limits the first visits must meet before the others start), `reduce.py` (Eureka! Stages 1-5), `ld_repairs.py` (the Stage 4 limb-darkening repairs), `soss_stage123.py` and `soss_to_specdata.py` (NIRISS SOSS Stages 1-3 in exoTEDRF, converted to Eureka! Stage 3 runs), `prefetch_ld.py` (the host's limb-darkening model), `white_fit.py` (each detector's white-light fit and the tilt-event screens), `planet_orbit.py` (one orbit for all visits of a planet), `soss_field_stars.py` (the light of neighbouring stars on NIRISS), `compare.py` (the pass bar), `least_squares_fit.py` (its fits of the published bins on a detector with no ramp, and the check of the sampled spectrum), `miri_sky.py` (the sky left under the MIRI trace, subtracted in Stage 3), `nircam_rows.py` (the row-by-row noise of NIRCam, subtracted in Stage 3), `extra_errors.py` (the NIRCam column and MIRI sky errors, written to `*_total_err.csv`), `shared_noise.py` (the noise the bins of a detector share, written to `*_correlation.csv`), `query_mast.py`, `manifest.py`, `targets.toml` (per-visit settings), `templates/` (Eureka! control files), `tests/` (pytest) |
| `code/retrieval_spec_builder/` | The builder of the retrieval specs (the specs themselves live in vulcan-retrieval), with `tests/` (pytest, run from this folder with the workspace `.venv`) |
| `code/so2_significance/` | The SO2 significance of each planet: `chemistry_table.py` (equilibrium gas table), `atmosphere.py` (the model), `gas_removal.py` (the two fits of one planet, with equilibrium or free gases), `run_survey.py` (every planet that is due), `published_wasp39b.py` (the check cases), `tests/` |
| `data/so2_significance/` | Its results: `<run>/<equilibrium or free>/result.json` and `so2_significance.csv`. Samples and logs are not in git |
| `data/inhouse_reductions/<Planet>/` | Products of one planet of the survey (all 18): `spectrum/`, `orbit.json`, `compare.json`, logs. Stage folders and raw data are not in git. Identical large files are hard links to one copy, so never edit a finished product in place: write a new file and rename it over the old one |
| `data/inhouse_reductions/queue/`, `manifest.csv` | The run's log and markers; the list of visits with the proof that each is a transit |
| `data/miri_blank_skies/` | The blank-sky exposures `miri_sky.py` reads |
| `data/retrieval_results/<planet>/` | Certificate, posterior and figures of a finished retrieval run. Made when the first run is copied here |
| `data/reduction_reference_files/` | Limb-darkening grids, a wavelength map and an old CRDS cache. Not in git |
| `records/planet_selection/`, `records/planet_parameters/`, `records/planet_papers/` | The sample search, the system and stellar numbers, the papers read. `papers.csv` gives the arXiv number of every paper text that a record names by file (`powell.txt:773` is line 773). The texts are not in git, as most licences forbid reposting: they are in the workspace's `papers_fulltext/`, in the same folders. Never commit one |
| `records/reduction_recipe_notes/` | Sources behind the recipe: the choice register, public control files, the driver check |
| `records/published_spectra/` | Published spectra, for checks only: `pass_bar_references/` is what `compare.py` compares with, `raw/` holds downloads and is not in git. Three reduction settings are read from here, none of them a depth: the G395H bin edges (the HAT-P-30b record), the MIRI bin edges (a WASP-39b table) and the NIRISS background model. `compare.json` files and logs written earlier name it under `data/` |
| `records/reduction_checks/` | Checks of single reductions (`<Planet>_checks/`, `audit/`, `ephem_check/`). `not_in_survey/` holds our reductions of WASP-94Ab and WASP-127b; the driver writes to `data/inhouse_reductions/`, so move a new one there |
| `records/retrieval_method_checks/` | Checks of the retrieval method (grid, model, opacity, sampler, spots, starts) |
| `paper_figures/` | The paper's figures as PNG, one file each. `_build/` holds the script of each, the shared style `science.mplstyle` and the PDFs (not in git) |
| `scratch/` | Throwaway work, not in git. Nothing tracked imports from it |

Logs, saved control files and JSON results written before this layout name the old one (`reductions/`,
`spectra/published/`, `planets/`, `specs/`, `checks/`). They are records and are left as written. vulcan-retrieval's
`scratch/` holds links into this folder under the old short names.

## Reductions

- Python: `/home/imalsky/VULCAN_Project/.eureka-env/bin/python` (Eureka! 1.4, jwst 2.0.1). Run it with `-E -s`.
- Tests: from `code/reduction_pipeline/`, `MPLBACKEND=Agg taskset -c 8-11 <python> -m pytest -q -p no:cacheprovider`.
- The run is the user unit `reductions`, started from a frozen copy of the committed code (`<frozen>`, made as below):
  `systemd-run --user --collect --unit=reductions --working-directory=<frozen>/code/reduction_pipeline
  -E TMPDIR=/home/imalsky/tmp -p StandardOutput=append:<paper>/data/inhouse_reductions/queue/unit.log
  -p StandardError=append:<paper>/data/inhouse_reductions/queue/unit.log
  /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s <frozen>/code/reduction_pipeline/run_queue.py`,
  with `<paper>` this folder's absolute path. Check it with `systemctl --user is-active reductions`; status
  lines are in `data/inhouse_reductions/queue/queue.log`.
- Markers in `data/inhouse_reductions/queue/markers/`: `VISIT.white` (white-light fits made), `PLANET.orbit`, `VISIT.done`,
  `trial.passed`, and `.failed` with the reason. A restarted queue goes on from them. To redo a visit, delete its markers and
  the `.orbit` and `.done` ones of its planet; before a full rerun, move the folder aside. A target whose Stage 3 output is kept, and was made at its mode's `stage3_revision`, resumes at
  Stage 4; older Stage 3 output is refused and the target starts from raw data. Raise a mode's `stage3_revision`
  (targets.toml `[defaults.<mode>]`) with every change that alters a visit's Stage 3 products (spectra, errors,
  masks, positions); a change shown to leave them identical (a new subarray path, a header-only keyword) does not
  raise it.
- Never edit a script in the copy a run uses: each step starts it anew. The queue and the runs outside it
  use a frozen copy of the code: `git archive <commit> code | tar -x -C scratch/frozen/<commit>`, with `data`
  and `records` links to this folder, so the code can be edited, tested and committed while they run. Run work in
  parallel up to the CPU cap and the disk floor; do not hold a run back for an unrelated edit or review.
- The queue uses lanes of 16 CPUs: two now, at most five (all 80 this machine allows). Before a start, check what else runs and set `LANES` in
  `run_queue.py` inside the free CPUs, and `ncpu` in `targets.toml` (the CPUs of one lane).
- The queue makes room for the machine's other users (`make_room.py`). It runs at idle priority, and once a minute leaves the CPUs
  others use and 32 more free: it moves onto fewer CPUs and starts no job that does not fit, and after 10 minutes cancels
  the newest jobs, which are done again later. It gets the CPUs back after 10 quieter minutes. `queue.log` says each change.
- The visits of `TRIAL` go first. Until `trial_check.py` passes them the others are only downloaded and extracted.
- A download starts once home has room for the visit's peak and `FLOOR_GIB` beside it; below
  `PAUSE_GIB` nothing starts. The queue then waits and says so in `queue.log`.
- The queue deletes no raw file; the maintainer decides when any go. It deletes only the Stage 1 and 2 files it wrote itself. Earlier products are moved to `superseded_<time>/`.
- Raw files of finished visits are zipped in place (`uncal/*_uncal.fits.zst`), as are the SOSS `*pixelflags.fits`. Before a visit is
  extracted again or a check reads them, unzip them with `zstd -d --rm <files>`: the drivers look for `.fits`, and the queue
  would download the raw files again. Some idle `scratch/` folders that scripts in `records/` read are zipped where they stood:
  unpack one beside its archive with `tar --zstd -xf <folder>.tar.zst`.
- MAST downloads fail now and then; the queue tries again for about six hours. Zenodo refuses this machine: the maintainer
  downloads a record by hand into `records/published_spectra/raw/zenodo_<record>/`.
- A failed pass bar stops that target with a `.failed` marker. Investigate before bringing it to the maintainer:
  trace the difference step by step, first to an explainable error in the published reduction (its code, control
  files or record) or to a stated difference of choice, with the size of each part. Bring the traced cause, or
  what is still unexplained. Never loosen the bar or swap the reference unasked. An accepted row in
  `accepted_comparisons.csv` says `known` only when a test shows that the check passes with the cause taken out.
- A change to a reduction setting is a numerics change: its source goes in `extensive_methods.md` "Reduction settings
  and their sources", it gets one independent review, and the affected visits are rerun (the review may run beside
  the reruns).
- Untrusted downloads (archives, papers) are unpacked in their own folder and read with `python -I`.

## Code

- Driver steps, run by hand from `code/reduction_pipeline/` with the Eureka! Python `-E -s`: `reduce.py T DET stage
  {1,2,3}`, `reduce.py T DET s4 {sci,pub}`, `reduce.py T s5 {sci,pub}`, `white_fit.py T`, `planet_orbit.py PLANET` (after `white_fit.py` on all its visits), `compare.py T`,
  `extra_errors.py T`, `shared_noise.py T`;
  `query_mast.py PROG OBS OUTDIR {list,download} DET[+DET] [SEG[+SEG]]` (exit 3: stalled); `manifest.py MAST_TIMESERIES_CSV`;
  `prefetch_ld.py DIR GRID M_H TEFF LOGG MODE OUT` (writes the host's interpolated limb-darkening model, the file
  Stage 4 gives Eureka!; `reduce.py` runs it); pass-bar references of a BOWIE-ALIGN
  spectrum: `records/reduction_checks/bowie_align_references/make_reference.py OUT_DIR WIDTH DEPTH_UNIT TABLE...`.
- Machine-dependent paths: the paper folder, exoTEDRF Python and CRDS cache in `run_queue.py`.
- `reduce.py` refuses any Eureka! release other than `EUREKA_VERSION_REPAIRED`. Stage 5 splits bins over the fixed
  `S5_NCHUNK` processes with fixed seeds, so results do not depend on the lane's CPUs.
- `targets.toml` tables merge `[defaults]`, `[defaults.<mode>]`, `[defaults.<mode>.<det>]`, `[<target>]`,
  `[<target>.<det>]`, later winning. A target is one visit of one mode; its paths are relative to this folder.
  `[[excluded]]` lists visits not reduced, with the reason. Templates (`templates/<template_set>/`) hold `$name`
  placeholders; one with no value is an error. Filled control files are saved in `<target>/ecf/`.
  `masked_wavelengths_um` (per detector, with its source) masks the columns a visit's paper or record leaves out;
  `pass_bar_excluded_um` lists the published bins the pass bar may then lack.
- Constants at the top: `reduce.py` (bin coverage, chain floor, static-flag rows, tilt step prior,
  limb-darkening grid); `ld_repairs.py` (limb-darkening row distance, the model's interval edge);
  `white_fit.py` (seed, screen limits and window, prior-edge check); `compare.py` (pass bar, agreement of the two kinds of fit);
  `query_mast.py` (parallel downloads, stall limit, smallest science file).
- `run_queue.py` top: `TRIAL`, `ORDER`, `LANES`, the disk limits, retries, the CRDS cache and context.
  `trial_check.py` top: its limits; the spectra it expects are in `records/reduction_checks/trial_expected/`.
- The driver handles the modes that have a `[defaults.<mode>]` table in `targets.toml`; `manifest.py` knows each
  mode's MAST filter token (its `MODES`) and refuses a visit whose filters do not hold it.
- Spec builder: from `code/retrieval_spec_builder/`, `<workspace python> build_survey.py [case ...]`;
  `comparison_status.py` prints each visit's status against its published spectrum; tests
  `<workspace python> -m pytest -q -p no:cacheprovider`. It writes into the `vulcan-retrieval` checkout beside
  this folder; a refused case is named and nothing is written for it. With no case named it sets up a full rerun, and
  stops if a spectrum is below its mode's current `stage3_revision`; cases built by name may use one in
  `held_stage3_revisions`.
- Builder settings: `planets.py` (cases, products, source files, Mie material), `spec_template.yaml` (run spec),
  `vulcan_template.yaml` (chemistry configuration), constants in `build_survey.py` (outlier listing, the helium line, opacity-grid
  wavenumber floor with and without MIRI, Tirr prior), `nominal.py` (starting profile), `uv.py` (blackbody tail);
  system numbers from `records/planet_parameters/`. Nothing in `code/` imports `records/` or `scratch/`.
- SO2 significance, from `code/so2_significance/`: `<workspace>/.prt-env/bin/python run_survey.py` fits every planet with both chemistries once all 15 retrievals have passed their end checks; the user timer `so2-significance` runs it every 15
  minutes when enabled (`systemctl --user is-enabled so2-significance.timer`), with its log in `data/so2_significance/run.log`. Edits reach the next planet it starts, so stop the timer and the service before changing the
  code. A change of the model or likelihood raises `REVISION` in `gas_removal.py`. The gas table is in `<workspace>/.prt-data/so2_significance/`; rebuild it with
  `JAX_PLATFORMS=cpu <workspace python> chemistry_table.py OUT.npz`. Tests: `<workspace python> -m pytest -q -p no:cacheprovider`.
- `records/reduction_recipe_notes/register/build_register.py`: run with the Eureka! Python and the CRDS variables;
  it rebuilds `choice_register.csv`. Lint: Ruff and mypy in `pyproject.toml`, hooks in `.pre-commit-config.yaml`,
  `tools/check_size_limits.py`.

## Science rules that are easy to break

- One method for every planet: no per-planet special case (`oracle.md`). A setting that differs by visit must
  come from that visit's paper and be listed with its source.
- A step for a mirror tilt event is fitted only where a paper identified the event; it is listed in
  `targets.toml` with that paper.
- The retrieval inputs (specs, spectra, chemistry configurations, UV files) live in vulcan-retrieval, under
  `runs/survey/` and `data/survey/`. Never point a spec at this folder.
- No file over 50 MB is committed.
- MIRI LRS past 10 um: the published WASP-39b spectrum drops there and nobody can explain it. Before any MIRI
  reduction work, read `methods.md` "Data" and `extensive_methods.md` "MIRI LRS past 10 um".
