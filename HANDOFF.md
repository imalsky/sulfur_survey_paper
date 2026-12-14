# Handoff, 2026-12-13 21:15 PST

Where the sulfur survey stands, for the next session. Read this, then `todo.md` (open work) and `methods.md`
(every decision and its reason). Delete this file once its items are picked up.

## In one paragraph

The sample is frozen at 20 planets (methods.md "Current state"). The blocker is todo item 1: our own reductions
of every NIRSpec and NIRCam transit, each passing a bar against the published spectrum. Phase 1 (NIRSpec G395H/M)
finished at 22:59 on Dec 13: four pass (HAT-P-26b, WASP-39b, HAT-P-12b, WASP-166b), two fail (TOI-1130b,
WASP-96b) and the reserve WASP-127b fails. A step rule for tilt events was added today; a second round of fixes to it was being made when this session
ended.

## Running now

- **Reductions queue** (phase 1 finished; the unit is stopped): user unit `reductions` (`systemctl --user is-active reductions`). Log:
  `reductions/queue/queue.log`. Markers: `reductions/queue/markers/` (`.done`, `.failed`, `.claimed`, `.staged`,
  `.downloaded`). Two lanes, CPUs 8-37 and 38-67, with downloads ahead of them. Code: `reductions/driver/`
  (`queue.sh`, `reduce.py`, `white_fit.py`, `compare.py`, `query_mast.py`).
  Target order: WASP-39b, HAT-P-26b, TOI-1130b, WASP-127b, WASP-96b, HAT-P-12b, WASP-166b.
  - Never edit a file in `reductions/driver/` while the unit runs. To swap code: `systemctl --user stop
    reductions`, copy the files in, delete the markers of any target to redo, then restart with the systemd-run
    line below. The queue clears every marker except `.done` at startup, and resumes a target at Stage 4 when its
    Stage 3 output is kept and its raw files are gone.
  - Restart: `systemd-run --user --collect --unit=reductions --working-directory=<paper>/reductions/driver
    -E TMPDIR=/home/imalsky/tmp -p StandardOutput=append:<paper>/reductions/queue/unit.log
    -p StandardError=append:<paper>/reductions/queue/unit.log /bin/bash <paper>/reductions/driver/queue.sh`,
    where `<paper>` is this folder's absolute path.
  - Downloads from MAST break now and then (ChunkedEncodingError, RemoteServiceError). The queue retries 4 times.
    HAT-P-12b's first attempt failed at 21:07, and attempt 2 was running.
- **Step-rule fixes: done in `reductions/driver_dev/`, NOT swapped in.** They wait for one independent review,
  because the search itself changed (a numerics change; see "The step rule" below).
- **NAS job 140338**: the WASP-39b production run. Its hard stop is about 08:20 Mon Dec 14. Do not pull on the NAS
  while it runs. Work on the NAS only when the maintainer asks. When it ends: todo item 6.

## Reduction results so far (pass bar: median |diff| < 0.5 sigma, < 5 % beyond 2 sigma, error ratio 0.7-1.4)

| Planet | Result | NRS1 / NRS2 median, error ratio | Note |
|---|---|---|---|
| HAT-P-26b | PASS | 0.35 / 0.36 sigma, 0.88 / 0.90 | offsets 8 / 25 ppm |
| WASP-39b | PASS | 0.24 / 0.20 sigma, 0.96 / 1.00 | after the step rule; tilt event of -2900 ppm mid-transit fitted |
| TOI-1130b | FAIL | 0.53 / 0.50 sigma, 1.40 / 1.49 | no step; the light curve scatters 1.9x pipeline error. The maintainer asked to find out why (todo 1) |
| WASP-127b | FAIL (NRS2) | 0.49 / 0.73 sigma, 1.00 / 1.00; 0 / 6 % beyond 2 sigma | a reserve, not a blocker; offsets 142 / 146 ppm; the published edges overlap or gap, so the match is approximate |
| WASP-96b | FAIL (error ratio) | 0.33 / 0.52 sigma, 1.48 / 1.59; 0 % beyond 2 sigma | spectrum agrees (offsets 48 / 124 ppm) but our errors are 1.5x; the reference is the survey's own G395H R300 file, with no source row in `published_data/manifest.csv`, so its errors are of unknown origin; only about 10 min of post-egress baseline. Find the reference's source before judging |
| HAT-P-12b | PASS | 0.45 sigma, error ratio 0.84 (NRS1 only) | offset 12 ppm |
| WASP-166b | PASS | 0.22 sigma, error ratio 0.93 (NRS1 only) | offset 43 ppm |

`TOI-1130b.done` was written by the old `compare.py`, which marked a FAIL as done. The new `compare.py` exits
nonzero, so a fail now leaves `.failed`.

## The step rule (committed 2da3c0a; text in `reductions/RECIPE_USED.md`)

After the joint white fit, the residuals are searched for a jump. Above 10 sigma, a step is added (time shared by
detectors, size free per detector; in Stage 5 the size is free per channel) and the fit is redone, up to 3 steps.
Codex (sol, high) found four problems. All four are fixed and tested in `reductions/driver_dev/`; tests and
outputs are in `reductions/step_test2/`:

1. False triggers at ingress and egress at very high S/N. Codex's synthetic jump-free curve with mismatched limb
   darkening scored 71 / 81 sigma. Leaving out the contact phases alone still gave 39 / 41 sigma: the limb-darkening
   error leaves a smooth slope across the transit floor. So the search now also cancels a local linear trend: four
   blocks of 15 integrations, `1.5(M0 - M-1) - 0.5(M1 - M-2)`, noise `sigma_pt sqrt(5/15)`. Codex's case now scores
   4.2 / 4.5 sigma. **This is the numerics change that needs an independent review (Codex) before the swap.**
   No search within 30 integrations of ingress, egress or either end of the visit.
2. Fewer than 60 usable integrations, or no search span outside ingress and egress, now stops the target.
3. Steps enter as one factor, 1 + the sum of sizes, the same as Eureka's StepModel (max difference 6.7e-12).
4. Stage 3 writes `STAGE3_COMPLETE`, and resume requires it. A failed move-aside fails the target. Stage 5
   refuses an existing Stage5 folder. compare.py refuses Stage 5 files older than orbit.json.

Results with the new code (white fits, 3000 steps):
- WASP-39b: step found at 36.8 / 22.7 sigma, -2895 / -2621 ppm; the same as before.
- HAT-P-30b, HAT-P-26b, TOI-1130b: no step, at most 4.5 sigma.
- WASP-127b: no step (6.4 / 6.7 sigma, at different times on the two detectors).

Not run: a Eureka Stage 5 or a full queue pass on the new files.

Swap, after the review:
1. Stop the unit, then copy `white_fit.py`, `reduce.py`, `compare.py` and `queue.sh` from `driver_dev/` to `driver/`.
2. Before any Stage 4 runs on the new code, run `/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I
   <paper>/reductions/step_test2/backfill_stage3.py --write`. It marks the finished Stage 3 runs (9 at dry run).
   Without it, unfinished targets are downloaded and reduced again. Run it again for any Stage 3 that finished
   under the old code after the first run.
3. Restart the unit. Commit the four files and RECIPE_USED.md as one change.

Note: the working copy of `reductions/RECIPE_USED.md` already describes the `driver_dev/` version. It is
uncommitted; the committed copy matches the running code.

## Decisions taken today (all in methods.md or todo.md)

- HD 189733b kept, with its -20 ppm starspot leak in H2S stated.
- Sample: 20 planets with the 4000 K host cut, and no mass-precision rule.
- UV: keep the current files and report the 200-row bound. Clouds: silicate Mie on the 3 MIRI planets.
- RT 5-12 um: no bug; bars at 3x each case's result (vulcan-forward c12f518).
- Tilt events: a fitted step by one rule for all planets.
- TOI-1130b: find out why it fails before choosing what it uses.

## Other open items (todo.md has the detail)

- Phase 2 and 3 drivers are not written: NIRCam, PRISM, and the HD 189733b spot-crossing window.
- The builder (`planets/build/build_survey.py`) expects `reductions/<planet>/spectra/<group>.txt`, while the
  reductions write `spectrum/*.csv`. Reconcile before building specs from in-house spectra.
- This folder is a local git repo with no GitHub remote yet. The root CLAUDE.md still says paper folders are not
  git repos.
- `vulcan-jwst-tool/scratch/v63_final` is held: the maintainer decides about PID 2710080, which was not started
  by these sessions.
- Untracked under `reductions/`: the per-planet output folders, `queue/`, `step_test/`, `step_test2/` and
  `driver_dev/`. The large products are git-ignored, and the small results (compare.json, spectrum/) are not yet
  committed.
