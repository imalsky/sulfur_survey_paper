## Review verdict

**I found no evidence that the running queue needs to be stopped or that its completed extractions need to be discarded.** I did find a genuine CPU-dependent Stage 1 behavior, several remaining stale-product paths, and a limb-darkening mismatch affecting the comparison grid.

I read all four commits with `git show`, inspected the installed Eureka! 1.4, jwst 2.0.1 and stcal 1.22.0 implementations, and checked available products and published data. I made no file changes.

## Findings, most serious first

### 1. The CPU count can change cosmic-ray flags

**`c671a0e` — `targets.toml:15`, `templates/S1.ecf:7`, `reduce.py:45`**

`ncpu` controls the JWST jump detector's `maximum_cores`. This changes how the detector is divided into row slices.

In the installed stcal:

- `jump/jump.py:203–220,255–283` divides the detector and reassembles neighboring flags.
- `jump/twopoint_difference.py:458–465` clears jump-only flags when an entire slice's group is flagged.
- `jump/twopoint_difference.py:562–568` treats saturated and unusable neighbors differently inside a slice than across slice boundaries.

I exercised these functions in memory on synthetic ramps with 32 detector rows, 110 integrations and the driver's six-sigma threshold. A row-wide jump produced zero flagged pixels with 32 slices and 384 with 18. An isolated jump beside an unusable pixel also produced different DQ values. An ordinary isolated jump gave identical results.

**The real-data check was reassuring.** WASP-15b NRS1 had both the previous 32-worker and current 18-worker reductions available. I compared all three segments.

| Product | Result |
|---|---|
| Stage 1 SCI, DQ, ERR, VAR_POISSON, VAR_RNOISE | Identical |
| Stage 2 same five arrays | Identical |
| Stage 3 all 14 stored arrays, including extracted flux and uncertainty | Identical |
| Static masked columns | Identical |

Stage 2 has no direct `ncpu` setting. Stage 3 parallelizes individual integrations. Stage 5 retains 32 fixed chunks, fixed seeds and single-threaded fit processes (`reduce.py:40,459–478`, `white_fit.py:177–187`). I found no direct change to its sampling scheme. Differences introduced upstream can propagate through all later stages.

**Before use:** Record 18 workers as part of the reduction provenance. Revision 4 currently admits both settings. Distinguish them before combining or resuming products across CPU configurations. The observed WASP-15b result gives no reason to restart this run.

The survey documentation also needs updating at `docs/RECIPE_USED.md:34,136`.

### 2. A failed detector lookup can lead to premature raw-file deletion

**`bb85740` review — `queue.sh:179–195`**

`process()` does not check whether `read ... < <(info "$t")` succeeds. With `set -u`, a failed producer leaves `dets` as an empty string. Both detector loops then execute zero times, and execution reaches deletion of `uncal`.

I reproduced the relevant Bash control flow with a failing producer and a harmless print in place of deletion. This is a pre-existing vulnerability in the modified function.

The queue also lacks a final independent check that every expected detector has a current, readable Stage 3 spectrum before deletion.

**Before use:** Fix before relying on unattended recovery. For this run, verify the detector records and integration counts. A lookup failure would ordinarily cause a later step to fail, so this is primarily a data-loss and re-download risk.

### 3. Completion markers can bypass revision checks, and concurrent queue launches can defeat claims

**`bb85740`, `c671a0e` — `queue.sh:112–135,211–245`**

Three separate issues remain.

- A retained `.done` skips the target before `kept_stage3()` checks its revision. Four `.done` files are tracked in Git. Their corresponding earlier comparison records lack the current revision.
- A second queue launch removes `.claimed` directories belonging to the first queue. Both launches can then process the same target.
- On the Stage 3 resume path, `.downloaded` is created before `.staged` in the same `touch` invocation. A lane can observe the first marker before the second exists and attempt Stage 1 without raw files.

I traced the shell branches and inspected the live marker directory. None of the ten active targets retained an old `.done` in the inspected working tree. The leftover WASP-127b markers are outside the target list.

Within a single uninterrupted launch, the atomic `mkdir` claim correctly prevents two lanes from taking the same target.

**Before use:** Verify current completion and revision records independently of `.done`. Fix marker validation and introduce a queue-wide lock before future unattended restarts.

### 4. Stage 3 provenance and fit freshness are still incomplete

**`bb85740` — `reduce.py:113–125,156–166,235–243,363–374`; `compare.py:37–62,125–135,150–171`**

The new chronological checks correctly reject the straightforward stale-fit cases. Several substitutes can still pass silently.

- `stage3_is_current()` checks only revision and whether `masked_columns` is a list. It ignores target, detector, observation, input identity and actual spectrum contents.
- Stage 3 can be run manually over an older Stage 2 folder and receive a fresh revision-4 marker.
- The comparison checks the Stage 3 completion marker's timestamp, not the spectrum file's timestamp. Replacing the spectrum inside a completed folder escapes detection.
- `fitted_rp()` checks fit CSV timestamps but does not establish the provenance of the sample files or `bins_*.txt`. Replacing a science bin file with another of equal length silently relabels fitted depths.
- A standalone comparison can overwrite science CSVs before failing on another detector, leaving an earlier successful `compare.json` in place.

I traced these paths through the driver and the retrieval builder. The builder checks `pass_all`, filename and revision at `code/retrieval_spec_builder/build_survey.py:139–156`, but does not bind the CSV contents to the comparison.

The queue's new `set_aside()` substantially reduces these risks during normal operation.

**Before use:** Verify the Stage 3 input directories and compare each bin file against the corresponding LCData `wave_low` and `wave_hi` arrays. Resolve any discrepancies before accepting the spectra. Durable provenance checks are warranted before manual reruns.

### 5. The published-grid limb-darkening mismatch remains real

**`bfaaf9d`, `7139760` — `reduce.py:194–220`; `templates/S4.ecf:33–40`**

The science-only guard leaves published bins exposed to the same Eureka! behavior that motivated the fix.

I verified that Eureka! uses the supplied lower and upper edges for flux extraction (`s4_genLC.py:495–496`), but consecutive lower edges for limb darkening (`generate_LD.py:69–74`).

TOI-1130b provides a concrete example. One NRS2 comparison bin spans 4.335270–4.371910 µm. Its limb darkening extends to 4.374755 µm, an extra **7.8% of the bin width**.

I reproduced the stored earlier coefficients exactly using the earlier `minmu=0.2`, then calculated both edge conventions using the current `minmu=0.1` and cached stellar grid. A synthetic BATMAN fit using the previous orbit and observation times gave maximum depth shifts of approximately 0.02 ppm on NRS1 and 0.43 ppm on NRS2.

**Before use:** Correct or quantify this before claiming exact published-band comparisons. The measured scale is small. I found no evidence that it changes the science spectrum or overturns the TOI-1130b verdict.

### 6. The edge join can conceal a genuine tiny gap or change column membership

**`7139760` — `reduce.py:211–221`**

The join cannot determine whether a difference was intentional. After rounding, its tolerance admits a difference of exactly one decimal step.

| Quantity | Maximum |
|---|---:|
| Change made by the join to an already rounded edge | 0.000001 µm |
| Change relative to the original unrounded edge, including rounding | 0.0000015 µm |
| Join alone at the affected G395H wavelengths | Approximately 0.0015 pixel |

A genuine unrounded gap approaching 0.000002 µm can round to a one-step gap and disappear. A two-step **rounded** gap is rejected.

I demonstrated a column changing membership using an upper edge of 3.300000 µm, a following lower edge of 3.300001 µm and a column at 3.3000005 µm. Eureka!'s half-open interval includes that column after joining.

For the actual science grid:

- Six NRS1 and five NRS2 boundaries move.
- The original adjacent-edge mismatches are all below 0.000000464 µm.
- Across the available Stage 3 wavelength arrays for six queued G395H targets, **no detector column changed membership**.

**Before use:** No correction needed for the examined grids. Check the remaining wavelength solutions when available. Apply a stricter input-grid policy if intentional sub-pixel gaps ever become supported.

### 7. The new edge-joining test cannot detect removal of the join

**`7139760` — `tests/test_driver.py:348–353`**

The `touching` portion of `test_a_bin_with_every_column_masked_is_refused` rounds to the following edges before the join executes.

```text
3.200000  3.300000
3.300000  3.400000
3.400000  3.500000
```

I disabled the join in memory and the assertion still passed. The example tests ordinary rounding.

The `bfaaf9d` large-gap example does exercise its guard. The `bb85740` timestamp and missing-column-list assertions are meaningful. I also confirmed that reverting the edge filter to `nearest` fails both new bad-column examples, while `mirror` passes.

`c671a0e` adds no automated reference-conversion or CPU-invariance test.

**Before use:** No product correction. Repair the regression test before relying on it to protect future grid changes.

### 8. A nonfinite autocorrelation estimate bypasses the chain floor

**Pre-existing — `reduce.py:437–443`; `compare.py:57`; `white_fit.py:152–156`**

An in-memory chain with a constant parameter returned `NaN` from `chain_over_tau()`. Both callers test only whether the result is below 20. That comparison is false for `NaN`.

An invalid chain can therefore escape this quality check.

**Before use:** Check that every reported chain statistic is finite and above threshold. Add an explicit finiteness guard.

## New targets and published references

### System parameters

All eight requested fields for both targets exactly match `records/planet_parameters/pscomppars.csv` and the saved `reduction_params.csv`. The transit durations match too.

| Parameter | WASP-94Ab | NGTS-2b |
|---|---:|---:|
| Period, days | 3.950190 | 4.511164 |
| Reference transit, BJD | 2458300.64763 | 2457759.1261 |
| a/R★ | 8.44 | 7.714 |
| Inclination | 88.7° | 88.5° |
| Rp/R★ | 0.1094 | 0.09619 |
| Teff | 6170 K | 6478 K |
| log g | 4.27 | 4.197 |
| [Fe/H] | +0.26 | −0.06 |

**WASP-94Ab — `targets.toml:227–244`.** The adopted values have published catalogue support. The archive combines an older period with a more recent transit epoch. The period associated with that epoch is 3.9502001 days. The JWST Eureka! white-light result gives a/R★ = 7.246, inclination 88.47° and Rp/R★ = 0.10606. Its stellar inputs are 6194 K, 4.210 and +0.320. [NASA archive](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/DisplayOverview/nph-DisplayOverview?objname=WASP-94+A&type=PLANET_HOST) · [Ahrer et al. 2025, Tables 1–2](https://evamariaa.github.io/files/ahrer-jwst-wasp-94ab.pdf)

The driver's predicted visit midpoint is about **9.7 minutes early**. The fitted orbit can accommodate this. The stellar difference deserves attention because I checked that it selects a different nearest Stagger gravity grid point, 4.5 versus 4.0.

**NGTS-2b — `targets.toml:247–264`.** The discovery ephemeris is legitimate. The JWST analysis uses 4.511123 days and the same stellar parameters as the driver. Its Tiberius weighted white-light solution gives a/R★ = 7.709, inclination 87.276° and Rp/R★ = 0.099292. [NASA archive](https://exoplanetarchive.ipac.caltech.edu/overview/NGTS-2) · [Fairman et al. 2026, Table 1 and Section 2](https://arxiv.org/html/2603.18332v1)

The driver's predicted midpoint is **35.4 minutes late**. I checked both predictions against the actual archived light-curve time spans. Both satisfy the driver's starting-time guard.

**Disposition:** Neither target has a transcription error requiring a restart. Check the fitted white-light solutions against the published values. Document the WASP-94Ab stellar-grid difference when interpreting its comparison.

### Is Tiberius a fair known answer for NGTS-2b?

**Yes, as a cross-pipeline validation.** It cannot establish exact reproduction of Eureka!.

Fairman et al. use Tiberius and ExoTiC-JEDI, with different extraction and fitting choices. Tiberius uses least-squares fitting, rescales photometric errors and fixes a common weighted orbit across detectors. The driver uses detector-specific orbits and samples the error multiplier. The paper reports small systematic differences around 4.2–4.8 µm, where ExoTiC-JEDI tends to be deeper. [Fairman et al., Sections 2.2–2.3](https://arxiv.org/html/2603.18332v1)

I independently compared the archived R100 reductions using the driver's offset and residual arithmetic, retaining 30 bins per detector.

| Comparison | NRS1 | NRS2 |
|---|---:|---:|
| NGTS-2b ExoTiC-JEDI minus Tiberius offset | +5.7 ppm | +17.7 ppm |
| Median absolute residual | 0.215σ | 0.226σ |
| Median error ratio | 1.049 | 1.008 |
| WASP-94Ab Eureka! versus Tiberius median absolute residual | 0.169σ | 0.154σ |

The NGTS-2b calculation pairs corresponding channels, whose reported wavelength centers differ slightly, so it is an indicative comparison. Both examples comfortably clear the numerical bar.

Expect pipeline-dependent offsets and channel differences of tens of ppm. A failure deserves investigation before attributing it to the driver. I see no evidence supporting a relaxed threshold specifically for this target.

### Reference conversion

**`c671a0e` — `records/reduction_checks/bowie_align_references/make_reference.py:24–39` at that commit.**

I checked all 122 output rows against the source archives.

- **WASP-94Ab:** The text header misleadingly says full width. The values are half widths. The independently stored HDF5 bin geometry confirms the script's interpretation.
- **NGTS-2b:** The second column is full width and the depths and errors are ppm. Both conversions are correct.
- Both detector splits correctly yield 30 and 31 bins.
- The radius conversion and linearized error propagation invert the arithmetic used by `compare.py`. The largest reconstructed depth discrepancy was approximately 0.000011 ppm.

The NGTS-2b text input is rounded. Its reconstructed edges differ from the higher-precision light-curve HDF5 edges by at most 0.00000072 µm. Using those HDF5 edges would remove the small published-grid discontinuities.

## Other checks that passed

- `bb85740` correctly increments the extraction revision to 4 and refuses older or incomplete records.
- The Stage 4 template change alters comments only. The installed clipping implementation indeed uses a moving boxcar mean.
- `set_aside()` covers both fresh and resumed passes, including white fits, bins, exported spectra and comparisons.
- The two new CPU sets each contain 18 CPUs and are disjoint.
- The G395M constant-R grid remains contiguous.
- The new program and observation identifiers agree with the recorded transit visits.
- The queue passes Bash syntax checking.

## What I could not verify

I did not execute the file-writing pytest suite, launch another reduction, modify markers or download additional data. I used read-only inspection and in-memory numerical checks.

The complete ten-visit products were unavailable during this review. In particular, I could not establish CPU equivalence for every detector, determine the final comparison verdicts, or measure the WASP-94Ab stellar-grid sensitivity through a complete refit.

**My recommendation is to let the current run continue, retain its provenance, and verify the completed products against the checks above before scientific use.**