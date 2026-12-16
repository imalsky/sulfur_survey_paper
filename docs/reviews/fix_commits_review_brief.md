You are an independent reviewer of a JWST transit data-reduction driver. Read-only: change no file.

Repository: /home/imalsky/VULCAN_Project/sulfur_survey_paper (git, branch main).
The driver is in code/reduction_pipeline/ (reduce.py, compare.py, white_fit.py, queue.sh, targets.toml,
templates/, tests/test_driver.py). It wraps Eureka! 1.4 Stages 1 to 5 for NIRSpec G395H and G395M.
Its settings and their sources are listed in docs/RECIPE_USED.md. A run of ten visits is in progress from this
code, and the queue deletes each visit's raw files after Stage 3, so a defect in Stages 1 to 3 costs a new
download.

Four commits have had no independent review. Read each with `git show <hash>`:

1. bb85740  changes made after an earlier outside review (comparison refuses stale fits, the queue moves old fit
   products aside, a bad-column edge case, the Stage 4 template).
2. bfaaf9d  the driver refuses a science-bin grid with a gap.
3. 7139760  science-bin edges that miss by one rounding step are joined, so the gap guard passes the G395H grid.
4. c671a0e  two new targets (WASP-94Ab, NGTS-2b) with their published reference spectra, made by
   records/reduction_checks/bowie_align_references/make_reference.py; queue lanes of 18 CPUs.

For each commit, check independently and report:

- Any defect that would change a spectrum, an error bar, or the pass/fail verdict of compare.py.
- Any way a stale or wrong product could be used silently (a fit older than its spectrum, a Stage 3 folder from an
  older revision, a marker left behind, two lanes writing the same folder).
- In 7139760: can joining edges within 1.5 rounding steps ever move a bin edge that was meant to differ, hide a
  real gap, or change which detector columns enter a bin? State the largest shift it can make, in um and in
  G395H pixels.
- In c671a0e: are the system parameters in targets.toml for WASP-94Ab and NGTS-2b consistent with the published
  values you know (period, mid-transit time, a/R*, inclination, Rp/R*, stellar Teff, log g, [Fe/H])? Is the
  reference for NGTS-2b (a Tiberius spectrum, since the record holds no Eureka! spectrum) a fair known answer for
  the pass bar in compare.py, and what difference between pipelines should be expected there? Does
  make_reference.py convert units and bin edges correctly?
- Whether the tests added in these commits can fail (name any that cannot).
- Whether the change of `ncpu` from 32 to 18 can change any Stage 1 to 5 result (not only its run time).

Form of the answer: a list of findings, most serious first. For each: the file and line, what is wrong, how you
checked it, and whether it must be fixed before the run's products are used. Then a short list of what you
checked and found correct. Say plainly what you could not check.
