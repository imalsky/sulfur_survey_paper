# Outside review: the retrieval spec builder and the cold spot-check's guard

The brief is `builder_review_brief.md`. The answer below is as returned, unedited.

## Findings

Ordered by severity across both parts. All execution checks were performed in memory with file writes intercepted. No workspace files were changed.

1. **CONFIRMED — Stale and failed reductions can enter a fit.**  
   `build_survey.py:83–90, 282–302`  
   The builder treats an existing CSV as an accepted spectrum. I reproduced successful builds for HAT-P-26b, HAT-P-12b, WASP-166b, WASP-96b and TOI-1130b using files whose Stage 3 markers lack the current revision required by `reduce.py:42,104–110`. The last two also have failed comparison records, although subsequent investigations explain their original failures. `extensive_methods.md:647–650,682` requires acceptance and fresh reductions.  
   **Fix:** Require evidence of the current reduction revision, a passed mode check and an accepted comparison or documented exception before building.

2. **CONFIRMED — Building a case can overwrite its published comparison spectrum.**  
   `build_survey.py:159,305–310`, `planets.py:23,26–27`  
   The generated G395H filenames collide with both published detector files for WASP-94Ab, WASP-15b, HAT-P-30b and NGTS-2b. I verified all eight existing files against their published Zenodo tables. For HAT-P-30b, `targets.toml:202–204` explicitly points the comparison pipeline at those same files, so subsequently comparing a reduction could amount to comparing it with itself. Other replaced published products remain in place, contrary to `extensive_methods.md:671–672`.  
   **Fix:** Preserve replaced published files in `superseded_published/`, update comparison paths and keep generated science products separate from immutable references.

3. **CONFIRMED — The cold spot-check can pass with NaN in both judged statistics.**  
   `warm_checks.py:168–194,226–235`  
   For two equally weighted posterior rows with varying `lnZ`, saved log likelihoods `[NaN, 0]` and finite cold likelihoods `[0, 0]`, I obtained `status="done"`, `worst_mean_shift_sigma=NaN`, `reweight_ess_frac=NaN` and no warnings. `raise_if_failed()` returned normally. Both threshold comparisons are false for NaN. A non-finite chemistry coordinate can also silently disappear from `judged` when another coordinate remains valid.  
   **Fix:** Reject non-finite matched likelihoods, invalid chemistry dispersions, and non-finite computed shifts or ESS before making the threshold comparisons.

4. **CONFIRMED — Overlap removal can discard bins in genuine coverage gaps.**  
   `build_survey.py:127–150`  
   Each mode is represented by its minimum and maximum edges, including any gaps between them. The real WASP-39b NIRISS order-one file has a gap from 2.533360 to 2.553175 µm. With a competing, noisier PRISM product containing a bin spanning 2.534–2.552 µm, the function removed that bin despite no NIRISS coverage there. Earlier pairwise cuts can create additional gaps with the same problem.  
   **Fix:** Compare and cut against the union of surviving bin intervals, resolving each connected overlap independently.

5. **CONFIRMED — A fully eliminated product can crash the next overlap comparison.**  
   `build_survey.py:127–130,150,302–303`  
   Give F322W2 two bins at 3.0 and 3.1 µm, a more precise NRS1 covering both and an NRS2 product at 4.0–4.1 µm. The first comparison empties F322W2, and the next raises `ValueError: zero-size array to reduction operation minimum which has no identity`. The empty-product cleanup comes too late. This is relevant to the multi-mode WASP-39b case.  
   **Fix:** Exclude empty products before every subsequent comparison and explicitly refuse a case with no surviving bins before creating its output directory.

6. **CONFIRMED — Partial overlaps can survive in both modes.**  
   `build_survey.py:135–150`  
   The overlap interval is computed from bin edges, but membership and removal use bin centres. For example, bins spanning 3.15–3.25 and 3.22–3.32 µm overlap by 0.03 µm, yet neither centre falls in the shared interval and both survive. I also reproduced a residual overlap near 3.72 µm using the available WASP-39b published PRISM spectrum as a stand-in for the missing in-house product.  
   **Fix:** Define an explicit boundary-bin rule and apply interval intersection consistently when comparing and removing overlapping bins.

7. **CONFIRMED — A surviving one-bin product produces an unreadable retrieval input.**  
   `build_survey.py:303–311`, `observations.py:79–82`  
   With three NRS1 bins at 2.7, 2.8 and 2.9 µm and a more precise competing product covering the first two, the builder writes a one-row NRS1 CSV. The retrieval immediately rejects it because its reader requires at least two rows. A one-row source CSV also fails earlier at `build_survey.py:88`.  
   **Fix:** Support single-row CSVs consistently in both readers or reject unsupported products explicitly before writing a case.

8. **CONFIRMED — Case writing is not atomic for failures after the missing-spectrum check.**  
   `build_survey.py:261–278,305–326`  
   Removing HAT-P-26 from the in-memory UV assignment table caused a `KeyError` after both science CSVs and the atmosphere file had already been written to the simulated output. An existing spec could therefore refer to a mixture of old and new inputs. Missing in-house files themselves follow the correct early-return path.  
   **Fix:** Validate and render the entire case before replacing any existing outputs, using staged files and an all-or-nothing publication step.

9. **SUSPECTED — The overlap error metric changes which instrument wins under the written rule.**  
   `build_survey.py:117–144`, `methods.md:147`, `extensive_methods.md:663–664`  
   The code compares median `σ√Δλ`, while the methods say to keep the smaller errors without defining that normalization. On the available WASP-39b NRS2/MIRI overlap, the median published depth errors are 121.52 and 105.70 ppm respectively, but the implemented metric gives 27.18 and 52.85 and removes the MIRI bin. The normalization has a defensible resolution-based interpretation, but the written rule does not establish it.  
   **Fix:** Specify the intended statistic explicitly in the methods and make the implementation and regression test use that definition.

10. **CONFIRMED — Mie opacity can remain enabled after every MIRI bin disappears.**  
    `build_survey.py:241–248,319–325`  
    Giving HAT-P-12b a MIRI spectrum containing only 10.5 and 11.5 µm bins produced a valid generated spec with `combo=[NIRISS,G395M]` and `cloud_model=powerlaw_mie`. The wavelength limits follow surviving products, while the cloud selection follows the original planet metadata. This conflicts with `extensive_methods.md:818–819`.  
    **Fix:** Select the Mie model and its priors only when the final product mapping contains MIRI.

11. **CONFIRMED — The outlier record can claim a removed bin was kept.**  
    `build_survey.py:102–110,298–303`  
    A seven-bin NRS1 product with a 10σ excursion at 2.9 µm and a more precise overlapping PRISM product produced a header saying the excursion was “kept”, although the overlap rule removed it. The diagnostic is calculated before the final bin selection.  
    **Fix:** Compute outlier diagnostics on the final surviving spectrum or record each flagged bin’s actual disposition.

12. **CONFIRMED — The MIRI edge tolerance admits bins outside the stated limits.**  
    `build_survey.py:28,290–291`  
    A bin whose upper edge is 10.0000005 µm passes the filter, despite `extensive_methods.md:372` requiring complete containment. This is a small boundary discrepancy and affects none of the four current published files.  
    **Fix:** Apply strict containment after accounting only for floating-point representation error, or document the permitted numerical tolerance.

13. **CONFIRMED — The ESS test does not establish that the guard works independently.**  
    `tests/test_run_nautilus_main.py:349–360`  
    The current fixture produces ESS share **0.0600** and mean shift **−0.4526σ**, so both guards fire. Removing the ESS warning fails the test, but changing the guard to fire only when another warning already exists passes it. Moving the favoured row from `z[7]` to `z[10]` produced ESS share 0.0600 and mean shift +0.0676σ, isolating the ESS failure.  
    **Fix:** Use the isolated fixture and assert that the ESS warning alone causes `raise_if_failed()` to raise.

14. **CONFIRMED — The negative-tilt test does not catch a one-sided mean-shift guard.**  
    `tests/test_run_nautilus_main.py:194–236,327–346`  
    The positive end-to-end tilt catches removal of mean-shift judgement, but the new negative tilt produces only −0.0871σ. Replacing the absolute-value comparison with a positive-only comparison still passes those checks. Using `TILT=-1.5` with the same six rows produced −0.1623σ and ESS share 0.9695.  
    **Fix:** Add the stronger negative tilt as a separate failure case and assert the mean warning and run failure.

15. **CONFIRMED — The report contradicts its own rejected-row results.**  
    `warm_checks.py:328–331,354–358`, `tests/test_nautilus_report.py:421`  
    The report fixture says 100 step-cap rejections were solved cold and 61 certified, while the preceding caveat states that step-cap rejections are not solved cold per run. The test explicitly requires that inaccurate statement.  
    **Fix:** State that the check re-solves a sample of up to 100 warm step-cap rejections and update the test accordingly.

## Checked and found correct

### Part 1

- **Sample membership:** Exact agreement with both sample tables and the local visit catalogue. All 15 planets, 21 in-house visits and 10 published visits match. No missing, extra or incorrectly numbered visits, wrong instruments or incorrect published source files.
- **Readers:** All 11 published source files resolve. I checked their headers, units and numerical values. The percentage-depth tables, Chubb leaf-three columns, Radica half-widths and ppm, Bell half-widths, and radius-ratio CSVs are read correctly. The radius-ratio conversion and averaged uncertainty propagation are correct for the actual files.
- **MIRI:** Before overlap removal, the current edge filter retains 20 WASP-39b, 19 HD 209458b, 25 HAT-P-12b and 20 WASP-80b bins. The HD 209458b bin centred at 9.89883 µm is correctly excluded using its inferred upper edge of 10.02255 µm.
- **Offsets:** The bluest surviving group is the reference, with one integrated ±600 ppm offset per other group. The two Kepler-12b visits remain distinct. WASP-39b SOSS order two correctly disappears below the blue cutoff. I found no duplicate or missing offset among surviving groups.
- **Missing spectra:** All ten currently incomplete cases returned without attempting output writes. There is no published fallback for an absent in-house spectrum.
- **Filename stems:** No mismatch for implemented modes. `compare.py:64–71` writes the final `G395H_NRS1`, `G395H_NRS2` and `G395M_NRS1` products. The driver does not yet produce `F322W2`, `F444W`, `PRISM_NRS1`, `PRISM_NRS1_v1` or `PRISM_NRS1_v2`. Those five stems remain prospective.
- **Opacity and settings:** All 15 molecules, including CS2, passed the forward model’s table-layout, coefficient and grid checks. The generated specs have 1,000 live points, 3,000 effective samples, a 100–700 K Tint prior, the 10,000-step chemistry cap and the intended cloud settings when MIRI survives. Several literal template values are obsolete, but the builder overrides them correctly.

### Part 2

- Reviewed both requested commits with `git show`. The ESS formula uses exactly the matched, cold-certified posterior draws, including replacement multiplicities and excluding rejected, frozen and uncertified rows. The strict `< 0.1` comparison is correct.
- **Zero certified rows cannot pass.** I reproduced the warning and resulting `WarmCheckError`.
- Removing the ESS guard fails the new guard test. Removing mean-shift judgement defeats the earlier positive-tilt run test, which has a +1.236σ shift and ESS share 0.233. The new moderate-tilt and ESS tests alone would miss that removal.
- The report correctly distinguishes judged mean shifts from diagnostic percentile shifts and handles older percentile-only records. The certificate preserves the ESS measurement.

I exercised the reader, builder, retrieval validation and spot-check paths with intercepted writes, including in-memory mutation checks. I did not run the filesystem-writing pytest suite or a full atmospheric retrieval.