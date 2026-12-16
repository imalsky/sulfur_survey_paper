# CLAUDE.md: the JWST sulfur survey paper folder

The survey's planet selection, in-house JWST reductions, checks and retrieval spec builder. The workspace root
`CLAUDE.md` holds the shared rules; this file adds what is particular to this folder. It is a git repository
(private, `imalsky/sulfur_survey_paper`), on `main`.

## Docs

- `oracle.md`: the goal and what success and failure are. Only the maintainer changes it.
- `methods.md`: the main rules, in at most 5000 words: a changed rule is edited in place, in the
  same commit as the change. It holds no status list: open work is in `todo.md`.
- `extensive_methods.md`: the smaller rules, and the numbers, sources and single-visit notes behind each
  rule, under the same headings. A new measurement or note goes there, or in the records file its heading names, never into
  `methods.md`.
- `docs/errors_found.md`: every error found in a published reduction, in Eureka! or in our own work: what it is, its
  size, and whether it changes a result. A new one is added when it is measured.
- `notes.md`: the methods tried, one entry each by topic: what was tried, the result, the verdict and where the
  record is. Search it before trying a method; correct an entry in place.
- `todo.md`: open work and the decisions waiting for the maintainer, as a short numbered list (one to three lines
  an item).
- `README.md`: the front page: what the folder is, its layout, and how to run the tests and the reductions.
- `code/docs/code.md`: how the code is built, its commands and functions, and where each setting is assigned.
- `code/docs/RECIPE_USED.md`: every reduction setting with its source. It must match the code in
  `code/reduction_pipeline/`.
- `docs/records/`: the result tables and source notes behind the rules: `reduction_check_results.md` (first),
  `recipe_notes.md`, `literature.md`, `published_records.md`, and two pages that scripts write
  (`open_choices.md`, `jwst_inventory.md`).
- `docs/reviews/`: each outside review with its brief, left as written: one page per field audit,
  `reduction_reviews.md` and `retrieval_reviews.md`.

Every Markdown file of this project is in git and pushed, `todo.md` included: here this replaces the workspace
rule that `todo.md` is a local file. A new or changed `.md` file is committed and pushed in the same pass.

Keep the number of Markdown files small: add to an existing page before making a new one. Seven are at the top
(`CLAUDE.md`, `oracle.md`, `notes.md`, `todo.md`, `README.md`, `methods.md`, `extensive_methods.md`), by the
maintainer's choice for this project. Pages about the code are in `code/docs/`; every other page is in `docs/`.
None goes into `data/` or `records/`: a script there writes a table or a log, and its notes go to a page under
`docs/`. A new outside review is added to the reviews page of its subject, with its brief after it. The only others are readme files that came inside a third-party
download or clone (under `records/reduction_recipe_notes/public_control_files/`, `records/planet_parameters/
downloads/`, `data/published_spectra/raw/`) and throwaway files in `scratch/`.

A result or decision is written for public reading: no personal names except cited authors, no machine paths
outside this workspace, no chat quotes.

## Where things are

Three top folders: `code/` is what runs, `data/` is spectra and reduction products, `records/` is how each choice
was made (a script beside the table or log it wrote).

| Path | What it is |
| --- | --- |
| `code/reduction_pipeline/` | The reduction code: `queue.sh` (the run), `reduce.py` (Eureka! Stages 1-5), `white_fit.py` (each detector's white-light fit and the tilt-event screens), `compare.py` (the pass bar), `query_mast.py`, `manifest.py`, `targets.toml` (per-visit settings), `templates/` (Eureka! control files), `tests/` (pytest) |
| `code/retrieval_spec_builder/` | The builder of the retrieval specs (the specs themselves live in vulcan-retrieval), with `tests/` (pytest, run from this folder with the workspace `.venv`) |
| `data/inhouse_reductions/<Planet>/` | Products of one planet: `spectrum/`, `orbit.json`, `compare.json`, logs. Stage folders and raw data are not in git |
| `data/inhouse_reductions/queue/`, `manifest.csv` | The run's log and markers; the list of visits with the proof that each is a transit |
| `data/published_spectra/` | Published spectra and their manifest; `raw/` holds downloads and is not in git |
| `data/retrieval_results/<planet>/` | Certificate, posterior and figures of a finished retrieval run. Made when the first run is copied here, after its numbers are in vulcan-retrieval notes "Runs" |
| `data/reduction_reference_files/` | Limb-darkening grids, a wavelength map and an old CRDS cache. Not in git |
| `records/planet_selection/`, `records/planet_parameters/`, `records/planet_papers/` | The sample search, the system and stellar numbers, the saved papers |
| `records/reduction_recipe_notes/` | Sources behind the recipe: the choice register, public control files, the driver check |
| `records/reduction_checks/` | Checks of single reductions (`<Planet>_checks/`, `audit/`, `ephem_check/`) |
| `records/retrieval_method_checks/` | Checks of the retrieval method (grid, model, opacity, sampler, spots, starts) |
| `scratch/` | Throwaway work, not in git. Nothing tracked imports from it |

Logs, saved control files and JSON results written before this layout name the old one (`reductions/`,
`spectra/published/`, `planets/`, `specs/`, `checks/`). They are records and are left as written. vulcan-retrieval's
`scratch/` holds links into this folder under the old short names.

## Reductions

- Python: `/home/imalsky/VULCAN_Project/.eureka-env/bin/python` (Eureka! 1.4, jwst 2.0.1). Run it with `-E -s`.
- Tests: from `code/reduction_pipeline/`, `MPLBACKEND=Agg taskset -c 8-11 <python> -m pytest -q -p no:cacheprovider`.
- The run is the user unit `reductions`:
  `systemd-run --user --collect --unit=reductions --working-directory=<paper>/code/reduction_pipeline
  -E TMPDIR=/home/imalsky/tmp -p StandardOutput=append:<paper>/data/inhouse_reductions/queue/unit.log
  -p StandardError=append:<paper>/data/inhouse_reductions/queue/unit.log /bin/bash <paper>/code/reduction_pipeline/queue.sh`,
  with `<paper>` this folder's absolute path. Check it with `systemctl --user is-active reductions`; status
  lines are in `data/inhouse_reductions/queue/queue.log`.
- Markers in `data/inhouse_reductions/queue/markers/`: `.downloaded`, `.claimed` (a lane took it), `.staged` (raw files
  deleted), `.done`, `.failed`. The queue clears every marker except `.done` at startup. To redo a target, delete
  its markers. A target whose Stage 3 output is kept, and was made at the driver's `STAGE3_REVISION`, resumes at
  Stage 4; older Stage 3 output is refused and the target starts from raw data. Raise `STAGE3_REVISION` with
  every change to Stages 1-3.
- Never edit a file in `code/reduction_pipeline/` while the unit runs: stop the unit first.
- The queue uses two lanes. Before a start, check what else runs and set the lanes inside the free CPUs:
  `LANES`, `DL_CPUS` and the thread counts in `queue.sh`, and `ncpu` in `targets.toml` (the CPUs of one lane).
- The queue downloads nothing below 40 GB of free home quota, and one G395M visit of a bright star peaks at 27 GB.
- MAST downloads fail now and then; the queue retries four times. Zenodo refuses this machine: the maintainer
  downloads a record by hand into `data/published_spectra/raw/zenodo_<record>/`.
- A failed pass bar stops that target with a `.failed` marker. Diagnose it and bring the evidence to the
  maintainer; never loosen the bar or swap the reference unasked.
- A change to a reduction setting is a numerics change: its source goes in `code/docs/RECIPE_USED.md`, it gets one
  independent review, and the affected visits are rerun.
- Untrusted downloads (archives, papers) are unpacked in their own folder and read with `python -I`.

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
