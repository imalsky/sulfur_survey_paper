# Review of the change that brings the driver to the WASP-15b baseline

An outside review (read-only) of commits `20c397e` to `cecce67`: the baseline settings, the static-flag column
rule, the reference paths and the WASP-15b target. The brief is `driver_baseline_review_brief.md`. What was done
with each finding is in `records/reduction_checks/results.md`.

**I found two bugs and several numerical risks.** The column coordinate is correct. The main concern is how the trace is estimated at the window boundaries.

I read the diff, the installed Eureka! and JWST source, the published controls and the reduction records. I checked saved FITS and HDF5 products and ran small in-memory Python checks. I changed no files and did not rerun the reduction.

## Bugs

1. **The trace filter can miss a flagged pixel at either window edge.** `reduce.py:138–146`

   `mode="nearest"` repeats the endpoint ten times. Its own value supplies the eleventh vote in a 21-point median. A bad endpoint therefore determines its own trace row.

   I reproduced this with a bright trace at row 15. Flagging its peak in every integration at either endpoint returned `[]`. Moving the flag one column inward returned the expected three columns.

   Use a median over the available neighbours without repeating the endpoint. Add a regression test for this case.

2. **The revision check can certify old fits as revision 3.** `compare.py:37–43,118–133`

   `stage3_revision` checks the newest Stage 3 directory and returns the driver's constant. It never establishes which Stage 3 run produced the fitted spectra.

   Rerunning Stage 3 alone leaves the old orbit and Stage 5 files mutually consistent under the existing timestamp check. Running `compare.py` then gives those old fits the new revision. `build_survey.py:123–126` would accept that revision.

   This is a code-path finding. I did not manufacture a stale run on disk.

## Risks

3. **The measured column-rule experiment used a different trace estimator.** `reduce.py:138–142`, `records/reduction_checks/outlier_bins/static_dq_columns.py:18–26`

   The experiment used the unsmoothed maximum of summed SCI. The driver excludes flagged pixels and smooths the maxima. The published comparison in `outlier_bins/column_rule.log:18–22` therefore does not establish that the new code selects the same columns.

   The gradual tilt itself looks safe over 21 columns. The sampled WASP-15b endpoints had stable peak rows. Weak illumination, sustained contamination and missing peaks remain risks. An entirely dark column selects row zero.

   I would check the new rule against WASP-166b columns 1095–1096 before relying on the measured improvement. The G395M Stage 2 files were unavailable for that check.

4. **The empty-bin guard and Eureka! use slightly different edges.** `reduce.py:194–210`

   The guard uses full precision. The file rounds to six decimals. I reproduced a float32 wavelength that changes bin membership across that rounding. I found no such membership change on the saved survey grids.

   The guard also excludes only the static list. Existing `optmask` values and Eureka!'s additional MAD rejection can still empty a bin. This is acceptable if the intended guarantee covers only static masking.

5. **The WASP-15b stellar parameters select a different limb-darkening model.** `targets.toml:218–220`, published `S4_nirspec_WASP-15_nrs1.ecf:41–42`, `baseline_w15/resolved_settings.py:27–30`

   The driver uses 6300 K and log g 4.35. The baseline uses 6371 K and 4.1811. I queried the installed ExoTiC-LD grid. These select 6500/4.5 and 6500/4.0 respectively.

   The settings comparison explicitly excludes these parameters. This is a real numerical departure worth recording, even if the catalogue policy is intentional.

6. **Resume validation does not require the new mask list.** `reduce.py:112–122,223–224`, `queue.sh:94–104`

   Older revisions are correctly refused. A revision-3 record missing `masked_columns` passes validation and subsequently raises `KeyError`. Normal successful runs write the key.

   Separately, `queue.sh:125,163–178,227–231` preserves old `.done` markers and moves old Stage 5 output aside only on a Stage 4 resume. A revision bump alone will therefore neither reprocess completed targets nor clear old fits for a fresh reduction. `reduce.py:434–437` refuses those existing fits.

7. **A completely empty visit produces a meaningless mask.** `reduce.py:135–146`

   A zero-integration array contributes all True to the AND and zero to the sum. That is correct alongside populated files. I verified it in memory. With only empty arrays, every column is selected. An empty file list also fails without a useful diagnostic.

8. **Eureka! computes limb darkening over different edges for noncontiguous bins.** Installed `S4_generate_lightcurves/generate_LD.py:69–74`, `reduce.py:181–188`

   This is pre-existing. Eureka! substitutes the next lower edge for each upper edge except the last. The WASP-127b NRS2 reference has an overlap of 0.01375 µm at CSV lines 33–34. Its light curve and limb-darkening calculation therefore cover different intervals.

## Nits and documentation

- `RECIPE_USED.md:66–67,131` gives 31 NRS2 bins and a 5.205 µm white-light limit. The coverage cut leaves 30 bins and 5.153894 µm on all seven saved G395H visits I checked.
- `RECIPE_USED.md:18–19` overstates the completeness of `resolved_settings.log`. The comparison substitutes an empty static list and excludes stellar parameters and wavelength limits.
- `RECIPE_USED.md:58` lists `p5thresh=10`. That matches the template, but Eureka! sets it to `None` for `meddata` in `s3_meta.py:148–153`.
- `RECIPE_USED.md:120` is stale relative to `targets.toml:188–225` and `queue.sh:14`. The queue also omits WASP-127b and WASP-15b.
- `templates/S4.ecf:27` calls the clipping filter a rolling median. Eureka! uses a moving mean in `lib/clipping.py:68–84`.

## Checks that passed

**Coordinates and array layout.** `reduce.py:141–146` returns zero-based Stage 2 array columns. This is exactly the coordinate Stage 4 uses.

- `astraeus/xarrayIO.py:116` creates `x` from `arange`.
- Eureka! `lib/util.py:216–217` trims with `isel`, preserving labels.
- `straighten.py:164–190` shifts rows within each column and updates wavelengths without changing `x`.
- `s4_genLC.py:346–369` unions both masks and matches the retained labels.

Neither `SLTSTRT1` nor `SUBSTRT1` should be added. I verified matching SCI and DQ shapes of `(230,32,2048)` or `(225,32,2048)` in all six saved WASP-15b calints files. The saved G395M spectra also start at `x=766`.

**Bins.** `reduce.py:194–205` preserves the alignment of `x` and `wave_1d`. I verified the HDF5 dimension scale. Dropped bins cannot trigger the new guard. The lower-inclusive, upper-exclusive comparison matches `s4_genLC.py:494–496`, including the final bin.

**Stage ordering.** `reduce.py:348–358` computes the list after Stage 3 returns successfully and before writing the completion record. `queue.sh:179–187` deletes Stage 2 afterwards. This ordering is correct.

**Templates.** I verified the following in the installed source.

| Setting | Result |
|---|---|
| Jump threshold 6 | Applied, `s1_process.py:176–179` |
| Expand mask 8 | Applied, `group_level.py:153–156` |
| Background limits 16/16 | Overridden to 17/16 with trace masking, `s1_meta.py:137–143` |
| Slit limits `None` | Parsed correctly and use the slit geometry, `s2_calibrate.py:225–236,273–279` |
| Median window 20 | Applied directly, `optspex.py:559–569` |
| MAD 7/21 | Applied, `outliers.py:53–64` |
| Box 5, maxiters 10 | Applied to binned and white curves, `s4_genLC.py:542–549,640–647` |
| `minmu=0.1` | Passed to ExoTiC-LD, `generate_LD.py:165–184` |
| Spaced Python list | Parsed correctly, `lib/readECF.py:240–251` |

**Reference paths.** `reduce.py:88`, `compare.py:142` and `build_survey.py:105` agree on the paper root. All 16 reference files are tracked. All 14 relocated files match their previous copies byte for byte. The two WASP-15b files reproduce the archived depths and mean errors to rounding precision.

**Tests.** Both new tests cover real behaviour. I exercised their numerical fixtures in memory. Removing smoothing adds columns 159–161 to the first result (`tests/test_driver.py:274–291`). Removing the empty-bin guard prevents the expected exception in the second (`:294–305`).

## Settings described as having no effect

I found **no hidden numerical effect** from the unused ramp-weight parameters, `bg_disp`, old Stage 2 skip names, disabled drift settings or `inst_filter` in `resolved_settings.log`.

One qualification matters. Stage 3 `p3thresh` is inactive with `bg_deg=-1`, but active with the adopted `bg_deg=0` (`background.py:207–217,263–268`). The recorded experiment tested its change only at −1 (`setting_steps.sh:54`). Its zero measured effect cannot be carried over to the adopted recipe.

Likewise, the identical WASP-15b results for `box_width` and `maxiters` are empirical. Both settings execute. `maxiters` also controls the MAD column test, which was disabled in that baseline experiment.