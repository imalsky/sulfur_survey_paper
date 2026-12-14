# CLAUDE.md: the JWST sulfur survey paper folder

The survey's planet selection, in-house JWST reductions, checks and retrieval spec builder. The workspace root
`CLAUDE.md` holds the shared rules; this file adds what is particular to this folder. It is a git repository
(private, `imalsky/sulfur_survey_paper`), on `main`.

## Docs

- `oracle.md`: the goal and what success and failure are. Only the maintainer changes it.
- `methods.md`: the record of every decision and its reason, and the state of the work. Read "Current state"
  first, then only the section a task needs. A changed decision or a new result goes there in the same commit.
- `todo.md`: open work and the decisions waiting for the maintainer. Local, not in git.
- `reductions/RECIPE_USED.md`: every reduction setting with its source. It must match `reductions/driver/`.

A result or decision is written for public reading: no personal names except cited authors, no machine paths
outside this workspace, no chat quotes.

## Where things are

| Path | What it is |
| --- | --- |
| `reductions/driver/` | The reduction code: `queue.sh` (the run), `reduce.py` (Eureka! Stages 1-5), `white_fit.py` (each detector's white-light fit and the tilt-event screens), `compare.py` (the pass bar), `query_mast.py`, `manifest.py`, `targets.toml` (per-visit settings), `templates/` (Eureka! control files) |
| `reductions/tests/` | pytest tests of the driver |
| `reductions/<Planet>/` | Products of one planet: `spectrum/`, `orbit.json`, `compare.json`, logs. Stage folders and raw data are not in git |
| `reductions/queue/` | The run's log and markers |
| `reductions/recipe_notes/` | Sources behind the recipe: paper notes, outside reviews, public control files, the driver check |
| `reductions/<Planet>_checks/`, `reductions/audit/`, `reductions/ephem_check/` | Checks of single reductions |
| `specs/` | The builder of the retrieval specs (the specs themselves live in vulcan-retrieval) |
| `spectra/published/` | Published spectra and their manifest; `raw/` holds downloads and is not in git |
| `planets/selection/`, `planets/parameters/`, `planets/papers/` | The sample search, the system and stellar numbers, the saved papers |
| `checks/` | Checks of the retrieval method (grid, model, opacity, sampler, spots, starts) |
| `scratch/` | Throwaway work, not in git. Nothing tracked imports from it |

## Reductions

- Python: `/home/imalsky/VULCAN_Project/.eureka-env/bin/python` (Eureka! 1.4, jwst 2.0.1). Run it with `-E -s`.
- Tests: from `reductions/`, `MPLBACKEND=Agg taskset -c 8-11 <python> -m pytest -q -p no:cacheprovider`.
- The run is the user unit `reductions`:
  `systemd-run --user --collect --unit=reductions --working-directory=<paper>/reductions/driver
  -E TMPDIR=/home/imalsky/tmp -p StandardOutput=append:<paper>/reductions/queue/unit.log
  -p StandardError=append:<paper>/reductions/queue/unit.log /bin/bash <paper>/reductions/driver/queue.sh`,
  with `<paper>` this folder's absolute path. Check it with `systemctl --user is-active reductions`; status
  lines are in `reductions/queue/queue.log`.
- Markers in `reductions/queue/markers/`: `.downloaded`, `.claimed` (a lane took it), `.staged` (raw files
  deleted), `.done`, `.failed`. The queue clears every marker except `.done` at startup. To redo a target, delete
  its markers. A target whose Stage 3 output is kept and marked `STAGE3_COMPLETE` resumes at Stage 4.
- Never edit a file in `reductions/driver/` while the unit runs: stop the unit first.
- The queue uses two lanes, CPUs 8-37 and 38-67, which is the whole CPU allowance on daw. Nothing else heavy runs
  beside it.
- MAST downloads fail now and then; the queue retries four times. Zenodo refuses this machine: the maintainer
  downloads a record by hand into `spectra/published/raw/zenodo_<record>/`.
- A failed pass bar stops that target with a `.failed` marker. Diagnose it and bring the evidence to the
  maintainer; never loosen the bar or swap the reference unasked.
- A change to a reduction setting is a numerics change: its source goes in `RECIPE_USED.md`, it gets one
  independent review, and the affected visits are rerun.
- Untrusted downloads (archives, papers) are unpacked in their own folder and read with `python -I`.

## Science rules that are easy to break

- One method for every planet: no per-planet special case (`oracle.md`). A setting that differs by visit must
  come from that visit's paper and be listed with its source.
- A step for a mirror tilt event is fitted only where a paper identified the event; it is listed in
  `targets.toml` with that paper.
- The retrieval inputs (specs, spectra, chemistry configurations, UV files) live in vulcan-retrieval. Never
  point a spec at this folder.
