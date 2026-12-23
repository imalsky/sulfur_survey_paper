# Errors found

**Only errors in other people's published papers, data products and public code go here. Our own errors, bugs, repairs and
corrections never do, not even as a sentence inside an entry: they go in `bugs_found.md` or `notes.md`.**

What each published error does to the survey's spectra, and how the driver avoids it, is in `notes.md` "What the published
errors do to our spectra", by the same item number. A mismatch whose cause is not shown is not an error yet: it is in
`notes.md` "Mismatches not shown to be errors".

Each entry names the paper, record or code, and says what is wrong, the evidence, how big it is and what it does to
the science: which result moves, from what to what, or that no conclusion changes. "I don't know" means nobody has
worked it out. A survey reduction ("ours") appears only as the yardstick that shows an error.
Numbers are tagged [M] measured, [E] estimated or [I] inferred. The evidence is in `notes.md` "Reduction checks:
results" under the heading named, or in the file each entry names. The item numbers have gaps, since other files cite
items by number.

| # | Where | Error | Size | Does it change a result? |
| --- | --- | --- | --- | --- |
| 1 | Published WASP-15b spectrum (Eureka!) | Cosmic rays not flagged in the last third of the visit | NRS2 about 70 ppm too deep, with a false slope; NRS1 27 ppm | Likely, for C/O: 0.57 without a detector offset and 0.38 with the offset their spectrum prefers (metallicity 41 to 32 times solar), if this error is what causes that offset, as inferred. The paper calls neither change significant, and its conclusion (metal-rich, C/O solar or lower) holds. |
| 2 | Published WASP-15b spectrum (Eureka!) | Two hot pixels not removed | Two bins about 70 ppm low | I don't know. Two points of their spectrum are about 70 ppm low (1 to 1.6 error bars); the effect on the atmosphere is not worked out. |
| 3 | Published WASP-15b files | The control files are not the ones that made the products | 21 to 27 ppm, only through error 1 | No. On its own it moves no depth (3 ppm once error 1 is fixed), but the spectrum cannot be reproduced from the files. |
| 4 | Published TOI-1130b table | Errors carry no inflation | Errors 1.38 times too small | No for their results. Fitting the table as printed overstates the detections: in their own fits, leaving out the extra noise raises CH4 from 2.6 to 3.7 sigma and H2O from 7.5 to 9.5 sigma. |
| 5 | Eureka! 1.4 and earlier | Gain map cut one pixel off | Up to 450 ppm in one bin | I don't know. It can move a single point by hundreds of ppm, but it has not been measured on any published spectrum. |
| 6 | Eureka! 1.4 | Outlier test on the median frame does nothing | Up to 630 ppm in one bin | I don't know. It is probably why two WASP-15b points are about 70 ppm low (error 2), with no atmosphere result worked out. |
| 7 | Eureka! 1.4 | Whole-frame background option returns NaN | The run cannot be used | No. The run returns nothing usable, so it cannot put a wrong number into a result. |
| 8 | The jwst cosmic-ray step at a high threshold | How many hits it flags depends on the length of each archive file; at threshold 15 it flags few or none | Cause of error 1; 6 ppm at threshold 15 on that visit's raw data | Yes, through error 1 (WASP-15b). I don't know about the two WASP-17b MIRI reductions that use the same threshold. |
| 11 | Six published records | Text and files disagree, or a setting does nothing | Not measured; none moves a published result found | No, none found. These are mistakes in text or settings files, and none was found to move a published result. |
| 13 | Old CRDS NIRSpec bad-pixel masks | One hot pixel per detector not flagged | Two bins 130 and 64 ppm | I don't know. HAT-P-30b's published points are likely unaffected; WASP-15b may have one point off. |
| 14 | Eureka! 1.4 and stcal 1.22.0 | Smaller code defects, most fixed upstream since | Two sized: read-noise term, errors up to 17 % too small; MIRI gain, 12 % | I don't know. Some error bars come out up to 17 % too small, which does not matter where the light-curve fit rescales them. |
| 15 | exoTEDRF | Code defects that break or mislabel a run; one integration per file left unmasked; a 96-row background model 10 rows off; the box extraction adds the wrong lower pixel; the 2.0.0 wavelength correction has the wrong sign | Wavelength sign: doubles the label error, 2 nm for a 1 nm error. Box edge: 23 ppm with 25 rows, 1.6 ppm with 35. The rest not separated: at most 1.5e-4 of one integration's flux, mixed with a file-end effect; the rest not measured | I don't know for most of these. The one published case traced, HAT-P-12b's wavelengths being 0.38 nm off, is far too small to matter. |
| 16 | NASA Exoplanet Archive spectra tables | `BANDWIDTH` is a full width in most tables and a half width in 15 of 65 | Bins twice too narrow if read as written | I don't know of any result it changed. Anyone who reads the column as written would use bins half as wide. |
| 17 | Published WASP-166b spectrum (Eureka!, Mayo et al. 2025) | Posterior median with limb darkening free in 0-1 reads low where the coefficients are near zero | About 3 ppm at 3 um to 28 ppm at 5 um | I don't know for their atmosphere (metallicity 37 times solar, C/O 0.28). Their spectrum is likely tilted by about 13 ppm per um, under half an error bar per point, shown with a test transit and not on their run. |
| 18 | ExoTiC-LD 3.2.1 with the MPS-ATLAS grids | Coarse model rows are treated as points, and a narrow bin takes one row | Up to 20 ppm in one G395 bin, 14 ppm in one NIRCam science bin | I don't know. Single points can be off by up to about 20 ppm, not measured on any published spectrum. |
| 19 | Eureka! 1.4 (`generate_LD.py`) | Band edges in angstroms are compared with the throughput edge in um, so the G395H and F444W throughput is always extended | 0 inside the shipped range | No. The numbers come out identical. |
| 20 | Eureka! 1.4 (Stage 4 column outlier test) | A column with any masked integration gets a NaN scatter and escapes both column tests | 0 on HAT-P-12b NRS1: no usable column is partly masked | I don't know of any published result it changes. |
| 21 | CRDS NIRCam grism wavelength maps before 2023-09-08 (specwcs 0060, 0059) | Off by up to 47.5 nm in F322W2 and 26.4 nm in F444W | Xue et al. 2024 (HD 209458b): up to 89 ppm, 2.1 errors, in one F322W2 bin [I] | I don't know whether Xue et al.'s C/O (0.11) or metallicity (3 times solar) moves. One point of their spectrum is likely off by up to 89 ppm (2 error bars). |
| 23 | ExoTiC-LD 3.2.1 (`_integrate_I_mu`) | A band is integrated only between the first and last throughput sample and model row inside it | Against the same model integrated exactly: up to 86.7 ppm, 1.42 bin errors [E], in a SOSS science bin; MIRI LRS at most 0.036 | I don't know. Points in narrow SOSS bins can be off by up to about 87 ppm (1.4 error bars), not measured on any published spectrum. |
| 25 | Published WASP-96b NIRSpec tables (Radica et al. 2026, Zenodo 17065171) | The NRS1 tables sit at a constant offset from the paper's figure and from the record's own light curves | 70 ppm | No. The paper's atmosphere fits let each detector shift freely. |
| 26 | Eureka! 1.4 (and main), Stage 4 | The column test runs before `mask_columns`, so masked columns still shape it | Up to 0.51 of a bin error in one bin; white light 0.03 | I don't know of any published result it changes. In tests, a point moves by half an error bar at most. |
| 27 | batman 2.5.1 (with numpy 1.26.4) | A big-endian time array (`>f8`, the FITS and HDF5 byte order) gives a wrong light curve, with no error | Up to 0.0227 in flux (22,694 ppm) on a WASP-39b-like test | I don't know of any affected result. A fit that hits it would be badly wrong, by up to 2 % in flux. |
| 28 | Eureka! 1.4, Stage 1 (`bias_correction smooth`) | The bias scale factor is smoothed inside each raw file, so the integrations near a file edge depend on where the archive cut the visit | 12-15 ppm rms in white light, up to +-44 ppm near a cut, on a stand-in file; depths 2 ppm or less | No. In a test on a stand-in file, transit depths move by 2 ppm or less and single points by a few ppm (13 at most). |
| 29 | Chubb et al. 2026 (HD 209458b MIRI LRS, Fig. 3 and Sec. 3.3) | The main spectrum is labelled a 2,000 cut with an exponential; it is the 10,000 cut with a linear baseline [I] | A reduction following the text: median 0.56 of the bar's error against 0.19 | No. Their spectrum and results stand; only the description is wrong, so someone following the text gets a different spectrum. |
| 30 | Beatty et al. 2024 (GJ 3470b F322W2, App. B.2) | Table 3 is said not to carry the 163 ppm offset; it does | 163 ppm, a constant | No. It is a constant 163 ppm, which any fit with a free offset removes. |
| 31 | Ashtari et al. 2026 (HAT-P-1b G395H) | Limb darkening of the spectroscopic fits stated two ways: model values as priors, and free in U(0, 1) | Depth errors 1.2-1.9 times theirs if fitted freely | No. Only the description of the fit is wrong, in one of the two places. |
| 32 | Ashtari et al. 2026 (HAT-P-1b G395H, journal table) | The FIREFLy errors copy the Eureka! lower errors (65 of 65 on NRS2); past 4.45 um the FIREFLy depths match Eureka! one bin bluer | Errors replaced; depths about one 20 nm bin off past 4.45 um [I] | No for their atmosphere results, which use the Eureka! spectrum. The published FIREFLy column cannot be used to confirm it. |
| 33 | Xue et al. 2024 (HD 209458b NIRCam, Sec. 2) | Both visits said to use BRIGHT2; the F444W raw headers say BRIGHT1 | A wrong description | No sign of it. Their code reads the setting from the data files. |
| 34 | exoTEDRF 2.3.0 Stage 3 light-curve clip; Radica et al. 2026 WASP-96b G395H light curves | A 3-sigma running-median clip replaces real transit-edge points, and the last 5 integrations get a median taken across egress | Transits about 96 (NRS1) and 83 ppm (NRS2) too shallow | Likely not for the conclusions: the paper says they still hold when refit with its other spectra, including a G395H one without this clip. The clip makes its G395H transits about half an error bar too shallow, and I don't know how far that alone moves the retrieved numbers. |
| 35 | Feinstein et al. 2023 (WASP-39b NIRISS SOSS, supreme-SPOON box spectrum) | The extraction box follows a reference trace said to match the measured one "to within a pixel"; it is up to 1.6 pixels off in the red | Order 1 depths about 10 ppm in the mean and 38 ppm past 2.07 um | No. The paper's atmosphere results use another reduction. |
| 36 | Powell et al. 2024 (WASP-39b MIRI LRS), all three reductions | The background subtracted under the trace is about 1 % lower than the signal there in blank exposures, and that light does not dim in transit | Depths too small: about 40 ppm at 5-6 um to 260 +- 60 ppm at 9-10 um (Eureka!, SPARTA); 140 to 250 ppm past 8 um (Tiberius) | Not for the SO2 detection, as far as checked: the correction does not weaken it. I don't know whether the SO2 amount changes, since the atmosphere fits have not been redone. |
| 37 | CRDS NIRISS SOSS wavelength maps (`jwst_niriss_wavemap` 0022 and 0020), in use since July 2022 | The shape of the order 1 solution is wrong at the red end | Labels 0.5-0.9 nm too blue at 2.15-2.30 um and 1.2-1.5 nm at 2.30-2.60 um; under 0.4 nm below 2.1 um | No at the resolution tested: no point moves by as much as one error bar. I don't know for higher-resolution tables. |

## 1. Published WASP-15b spectrum: cosmic rays left in the baseline after the transit

- **Who:** Kirk et al. 2025 (arXiv:2410.08116), the Eureka! reduction, Zenodo 14779026.
- **What:** their detector images have no cosmic-ray flags in the last 165 of 685 integrations, on both
  detectors. Earlier integrations have 0.3 % of pixels flagged [M]. Those 165 integrations are the whole baseline
  after the transit.
- **Proof:** over those integrations their images hold 1574 ppm more flux in the aperture than ours, and
  1565 ppm of it sits in the 0.39 % of pixels that our cosmic-ray step flags [M]. With our cosmic-ray step
  switched off for the same data, our light curves match theirs after the transit to 8 +- 8 ppm [M].
- **Cause (found):** the pipeline's cosmic-ray step clips each pixel across the integrations of one file, using
  a scatter that holds the hit itself. So a hit can never stand more than about the square root of the number of
  integrations above it. With their threshold of 15 and a last file of 165 integrations, no hit can be flagged
  at all [M, `sigclip_limit.log`: the limit is 40 times the noise at 260 integrations, and infinite at 165].
  Their files say threshold 10 for NRS2, which would still flag hits; its images have none, so NRS2 was
  probably run at 15 too [I].
- **How big:**
  - The extraction removes most of the extra flux. What is left makes their baseline after the transit too
    bright by 148 +- 15 ppm on NRS2 and 53 +- 4 ppm on NRS1 [M].
  - Their NRS2 depths are 72 ppm too deep in the mean, about 1 of their error bars per bin and 0.8 % of the
    depth [M, full Eureka! fit]. The excess grows to the red: a false slope of about 70 ppm per um across NRS2
    [M, least-squares fit].
  - Their NRS1 depths are 27.0 ppm too deep: their recipe on our Stage 1 at threshold 6 with both Eureka!
    repairs, under their orbit and their NRS1 limb-darkening rule [M, least-squares fit,
    `records/reduction_checks/baseline_w15/offset_close.log`]. On the same base NRS2 reads -71.1 ppm [M,
    `notes.md` "Setting steps on WASP-15b"].
  - So NRS2 sits about 44 ppm too high against NRS1.
- **Does it change a result?** Likely, for C/O: 0.57 without a detector offset and 0.38 with the offset their spectrum prefers (metallicity 41 to 32 times solar), if this error is what causes that offset, as inferred. The paper calls neither change significant, and its conclusion (metal-rich, C/O solar or lower) holds.
- **What the paper saw:** it could not explain a 38 ppm offset and a slope on NRS2 between its Eureka! and Tiberius
  spectra, and its retrieval on the Eureka! spectrum prefers a detector offset of 52 +22/-21 ppm at more than 3 sigma.
  It states that its conclusion (metallicity above solar, C/O solar or below) holds on both reductions. That the error
  explains the offset, the slope and the C/O shift is inferred [I].
- **Is it in other published spectra?** Not in the two we could test. TrES-4b's published images, from the same
  team, are flagged evenly in all files [M]. HAT-P-30b's published light curves mask 1 point of 56,425, and our
  reduction from raw data matches that spectrum to 13 and 11 ppm [M].
- Evidence: "WASP-15b baseline, first rung" and "second rung"; `records/reduction_checks/baseline_w15/`.

## 2. Published WASP-15b spectrum: two hot pixels left in

- **Who:** Kirk et al. 2025, as error 1.
- **What:** two detector columns on NRS1 hold a hot pixel that no flag marks. Their own depths are 6398 and
  6659 ppm, against 8754 +- 413 ppm for the columns around them [M].
- **How big:** the bins 3.578-3.614 um and 2.846-2.875 um are about 70 ppm low, 1.6 and 1.0 of the published
  error [M].
- **Does it change a result?** I don't know. Two points of their spectrum are about 70 ppm low (1 to 1.6 error bars); the effect on the atmosphere is not worked out.
- **Possible cause [I]:** their Stage 1 used jwst 1.12.2 with `jwst_1242.pmap` [M,
  `records/reduction_checks/baseline_w15/jump_flags.log`]. On HAT-P-30b the bad-pixel mask of `jwst_1253.pmap`
  leaves one hot pixel unflagged in NRS1 column 1861, inside the 3.596 um bin (item 13). The first of the two
  bins here (3.578-3.614 um) holds that wavelength, so it is probably the same pixel; the WASP-15b mask file and
  pixel row were not checked.

## 3. Published WASP-15b files: the control files did not make the products

- **Who:** Kirk et al. 2025, as error 1.
- **What:** the record's files and the paper say a 5 sigma clip of the light curves. The published light
  curves were clipped at 3 sigma with a box of 5: this reproduces 289 of their 304 masked points on NRS1 and 378
  of 409 on NRS2 [M]. The NRS2 file also switches on a second clip that the products do not show. The paper says
  the second limb-darkening coefficient is free in all fits; on NRS2 it is fixed [M].
- **How big:** the 3 sigma clip against 5 sigma moves the mean depth by 21 to 27 ppm, but only because of
  error 1. With cosmic rays flagged, the two clips agree to 3 ppm [M].
- **Does it change a result?** No. On its own it moves no depth (3 ppm once error 1 is fixed), but the spectrum cannot be reproduced from the files.

## 4. Published TOI-1130b table: errors with no inflation

- **Who:** Barat et al. 2026 (arXiv:2605.02036).
- **What:** the tabulated errors are the fitted ones. Their own retrievals have a reduced chi-square of 1.81
  (free chemistry) and 1.9 (equilibrium) on them; the free one falls to 1.01 once it fits an inflation. So the errors
  are about 1.35 to 1.38 times too small [M, `records/planet_papers/pdf/barat26.txt:493-500`, `:593`].
- **Does it change a result?** No for their results. Fitting the table as printed overstates the detections: in their own fits, leaving out the extra noise raises CH4 from 2.6 to 3.7 sigma and H2O from 7.5 to 9.5 sigma.
- **In their own fits:** without the inflation term H2O, CH4, CO2 and SO2 are detected at 9.5, 3.7, 4.2 and 3.9 sigma;
  with it at 7.5, 2.6, 3.3 and 3.6 [M, `records/planet_papers/pdf/barat26.txt:377`, `:497-501`].

## 5. Eureka! 1.4: the gain map is cut one pixel off

- **What:** Eureka! cuts the gain map one row and one column away from the science frame. A good pixel then
  gets its neighbour's gain. The same code is in v0.10 and in the version the WASP-15b and KELT-7b papers used
  [M]. The developers removed it after release 1.4: their issue 901 is closed, with fix commits c306bb7751 and
  7bde191448 [I, as the search of the issue tracker read it, `notes.md` "Outside reviews: public code and issue
  trackers"; not re-read].
- **How big:** it matters where the neighbour is a bad pixel. In a reduction of WASP-166b's raw data two pixels on the trace peak read
  563 and 591 electrons against about 37,000 around them, in a bin that was 447 ppm too deep (5.8 sigma) [M].
- **Does it change a result?** I don't know. It can move a single point by hundreds of ppm, but it has not been measured on any published spectrum.

## 6. Eureka! 1.4: the outlier test on the median frame does nothing

- **What:** the test that should remove hot pixels from the extraction profile changes no pixel, because a
  masked pixel turns its row's statistics into NaN [M]. Their issue 903 is closed with no fix commit found, and
  the shipped statistics stay the default [I, as the search read it, `notes.md` "Outside reviews: public code and
  issue trackers"; not re-read].
- **How big:** an unflagged hot pixel stays in the extraction. On HAT-P-12b one column read 14,729 ppm against
  about 19,500 ppm around it, and its bin was 628 ppm too shallow (3.8 sigma) [M]. Error 2 is the same effect.
- **Does it change a result?** I don't know. It is probably why two WASP-15b points are about 70 ppm low (error 2), with no atmosphere result worked out.
- **On WASP-15b:** the published files set `median_thresh 5` [M], and on the same visit's raw data a working test
  removes the two hot pixels of error 2 and raises their bins by 73 and 64 ppm [M,
  `records/reduction_checks/baseline_w15/repair_bins_nrs1.log`]; that the test did nothing in the Eureka! build the
  paper ran is not checked [I].

## 7. Eureka! 1.4: the whole-frame background option returns NaN

- **What:** with `bg_deg` below 0 the background is the median of the masked pixels, which is NaN [M]. The
  WASP-15b record's NRS2 file uses this option, so it cannot run in 1.4 as written.
- **Does it change a result?** No. The run returns nothing usable, so it cannot put a wrong number into a result.
- **State:** fixed upstream after 1.4 (commit 1643f38cf1) [I, as the search read it, `notes.md` "Outside reviews:
  public code and issue trackers"; not re-read].

## 8. The cosmic-ray step depends on how the archive cuts the visit into files

- **What:** the cause of error 1. For a file of 100 integrations or more, the jwst cosmic-ray step clips each
  pixel across the integrations of that file, with a scatter that holds the hit itself. The smallest hit it can
  flag is then set by the threshold and by the file length [M, `sigclip_limit.log`, checked against the
  library call]:
  - threshold 15: 40 times the noise at 260 integrations, 93 at 230, 225 at 225, and nothing at 223 or fewer;
  - threshold 10: 13 to 16 times the noise at 165 to 260 integrations, 24 at 120, 100 at 100;
  - threshold 6 or lower: close to the threshold.
- **Shown on the raw data:** the WASP-15b record's threshold of 15 was run on NRS1, on today's archive files
  of 230, 230 and 225 integrations. It flags 0.0023, 0.0023 and 0.0014 of pixels, with the step at the file
  boundary. With the step's other method (each ramp tested alone; 44 groups a ramp) it flags 0.0051 in the first
  file and 0.0051 in the last, as often on the trace as off it [M, `jump_method.log`]. At threshold 10 (NRS2)
  the three files agree at 0.0039 [M].
- **How big:** on WASP-15b the other method on every file moves the mean NRS1 depth by 6 ppm (threshold 15:
  -26.6 against -32.8 ppm from the published spectrum) and the mean NRS2 depth by 0.3 ppm (threshold 10: -75.8
  against -76.1), with one fit recipe on both [M, `rung1_depths.log`, `rung1_twopoint_depths.log`]. So at
  threshold 10 and files of 225 integrations or more the two methods agree; the defect at 15 is worth 6 ppm.
- **Who else:** of the 60 published Stage 1 control files on disk, three set 15 (WASP-15b NRS1, and two for
  WASP-17b MIRI); the rest set 4 to 10 or skip the step [M]. TrES-4b and HAT-P-30b, from the same team, set 10
  and are flagged evenly, as the limit predicts [M]. The same call is in jwst 1.12.2 and 2.0.1 [M, code read].
  Upstream reports cover parts of it [I, as the review of the jump step cites them; not re-read]: jwst issue 10559
  (missed jumps from a scatter that holds the hits; it proposes a MAD clip), jwst issue 10644 (the switch on the
  integration count), Eureka! issue 846 (`notes.md` "Outside reviews: public code and issue trackers"), and
  Carter et al. 2025 (arXiv:2505.05571: SOSS jump and ramp methods differ by tens to hundreds of ppm). No
  published account of the dependence on the file length was found.
- **Does it change a result?** Yes, through error 1 (WASP-15b). I don't know about the two WASP-17b MIRI reductions that use the same threshold.

## 11. Published records: text and files disagree, or a setting does nothing

None of these moves a published result that we found; each costs a replica a step. Each is shown by the file and
line named; where it is the paper against its own record, that is all the evidence says. State: none reported to
the authors; the replicas follow the files.

- **Does it change a result?** No, none found. These are mistakes in text or settings files, and none was found to move a published result.

- **WASP-39b MIRI, Powell et al. 2024 (Zenodo 10055845):** the text trims "the first 10 integrations" and
  extracts "columns 11–61" (`records/planet_papers/pdf/powell.txt:773`, `:739`). The record's Stage 5 file (in
  `data/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/`, `Eureka!_ECF_files/`)
  removes 9 (`manual_clip [[None,9]]`, `S5_wasp39b_transit_lrs.ecf:19`) and its Stage 3 file sets
  `xwindow [11, 60]` (`S3_wasp39b_transit_lrs.ecf:12`) [M].
- **HAT-P-12b SOSS, Heinke et al. 2026 (Zenodo 19356398):** the text says CRDS context 1290
  (`records/planet_papers/pdf/heinke.txt:175`); the record's run script
  (`data/published_spectra/raw/zenodo_19356398/unpacked/Reduction/run_DMS.py:23`) forces `jwst_1293.pmap` [M].
  The replica follows the code. CRDS now marks context 1290 as invalid, and with that set aside both
  contexts resolve to the same file for every reference type the reduction uses, so the mismatch changes
  no number [M, `records/reduction_checks/baseline_soss/replica/logs/crds_context_jwst_1290.log` and
  `crds_context_jwst_1293.log`].
- **WASP-39b PRISM, Schleich et al. 2025 (Zenodo 17295045):** its Stage 3 background rejection (`p3thresh 5`,
  `S3_wasp39b_nirspec_prism.ecf:27`) can never reject a pixel. Its Eureka! takes a plain standard deviation of
  the fit residuals (`src/eureka/S3_data_reduction/background.py:264` at Eureka! commit 3c10926, the build
  the paper names), and with 11 to 13
  background pixels a column the largest possible deviation is 3.2 to 3.5 of it (Samuelson's bound, the square
  root of n - 1) [M, code read and arithmetic; `notes.md` "Outside reviews: draft recipes of the other modes",
  NIRSpec PRISM]. The record's hand pixel mask covered for it. Its Stage 4 file also sets keys its comments mark
  as local additions (`clip_white`, `sigma_whitelc`, `whitelc_mask`, `S4_wasp39b_nirspec_prism.ecf:38-40`),
  which Eureka! 1.4 does not read [M, source searched]; the paper names a development build, Eureka! 0.10.dev0+g3c10926
  [M, `records/planet_papers/pdf/schleich25_w39prism.txt:1157`].
- **WASP-39b NIRCam F322W2, the ERS record (Zenodo 10161743):** the paper and the public control file give an
  extraction half-width of 9 pixels (Ahrer et al. 2023, `records/planet_papers/pdf/ahrer23_w39nircam.txt:551`;
  `records/reduction_recipe_notes/public_control_files/ERS_NIRCam/ecf/S3_nircam_wasp39b.ecf:25`). The record's
  Stage 4 file names its input `S3_nircam_wasp39b_ap5_bg14_SpecData`, half-width 5, and with 5 our absolute
  flux matches the record to 0.7 % [M, `notes.md` "NIRCam pilot"]. Size: 15 ppm rms, 0.37 sigma at most. The
  record's spectra also span columns 4-1723, where the text says 4-1704 (`:542`) [M].
- **WASP-107b NIRCam, Welbanks et al. 2024 (Nature 630, 836):** the Methods fit "a quadratic trend in time";
  the record's Stage 5 parameter files for F322W2 and F444W list c0, c1, c1 and no c2, which Eureka! 1.4 reads as a
  linear trend. The released spectra behave as quadratic fits: regressed on the quadratic-minus-linear change of
  our refits they give 0.49 +- 0.07 (F322W2) and 0.53 +- 0.04 (F444W), against 0 for linear and 1 for quadratic
  [M, `records/reduction_checks/WASP-107b_checks/f322w2_slope/logs/`]. On F444W the released spectrum matches a
  quadratic fit with the file's prior width on the second coefficient (the width is inferred from the match): refitting our light curves with their whole recipe and
  c2 under N(0, 0.01) leaves -0.6 +- 4.9 ppm against it (shape chi2 4.8 over 73 bins, residual slope +1.4 ppm/um),
  against +44.3 (16.2, -64 ppm/um) linear and -26.9 (12.6, +21) with c2 free; widths of 0.005 and 0.02 fit worse,
  and the regression coefficient is 0.91 +- 0.27 [M, `records/reduction_checks/flat_offsets/w107/quad_prior.log`, `quad_prior_sens.log`]. The
  archived file, read as Eureka! stores it (a dict, so the second c1 overwrites the first), runs linear, so it is not
  the file that made the spectrum [I].
- **WASP-80b MIRI, Triantafillides et al. 2026 (arXiv:2604.13168):** the text gives the MIRI date as
  24 September 2023 in one place and UT 2022 September 24 in the methods
  (`records/planet_papers/pdf/triantafillides26_w80.txt:50`, `:126`); MAST has 1177/1 on 2022-09-24
  (`records/planet_selection/all_jwst_visits.csv`) [M]. A typing error.
  Two more in the same record (Zenodo 25105532, `LRS_ECFs/`): the text says the LRS limb darkening was fixed to
  the poly-shifted MPS2 model (Sec. 3.8), while the spectroscopic fit file frees quadratic u1 and u2 with U(-1, 2)
  (`S5_wasp80b_transit_white_fitpar.epf:28-29`, the fixed block commented out; the spectroscopic ecf points at this
  file), and its table holds Kipping q1, q2 under a quadratic law; and the text removes the first 200 integrations
  (`triantafillides26_w80.txt:189`) where the Stage 5 files clip 800 (`S5_wasp80b_transit.ecf:28`). Free limb
  darkening alone adds 12 % to our errors and moves our depths 69 ppm rms on this visit [M, `notes.md` "MIRI
  pass-bar traces: WASP-80b and HAT-P-12b"]; which setting made the published spectrum is not shown.
  And for F444W: the text fixes the spectroscopic fits of all three pipelines to the Table 1 joint-fit orbit
  (`triantafillides26_w80.txt:195-196`; a/R* 12.622, i 88.930 deg [I], read by size, the table's labels being lost
  in the text), while the Eureka! fit file fixes a/R* 12.65, i 88.985 and its own t0 and P
  (`S5_WASP80b_transit_F444W_Arnold_withSpots_fitpar.epf:11-15`), the values Sec. 3.7.3 gives for tshirt (`:230`).
  On our light curves the Table 1 orbit gives depths 25 ppm higher in mean and a slope 1.6 ppm/um lower [M,
  `records/reduction_checks/WASP-80b_checks/f444w_slope/`]. It does not change the spectrum's shape.
  F322W2 has the same mismatch (fit file a/R* 12.65, i 88.985): +19 ppm in mean, -3.8 ppm/um; and its fit removes
  100 integrations where the text states a trim only for F444W (-0.2 ppm/um) [M,
  `records/reduction_checks/WASP-80b_checks/f322w2_slope/`].

## 13. Old CRDS NIRSpec bad-pixel masks leave one hot pixel per detector unflagged

- **What:** the masks of `jwst_1253.pmap` (`jwst_nirspec_mask_0074` NRS1, `_0073` NRS2) give 0 to one pixel
  that the masks of `jwst_1535.pmap` (`_0077`, `_0079`) flag DO_NOT_USE and HOT: NRS1 column 1861 and NRS2 column
  1353, full-frame rows 973 and 981 [M, `records/reduction_checks/HAT-P-30b_checks/testB_version_bins/result.json`].
- **How big:** HAT-P-30b rerun under jwst 1.12.2 and `jwst_1253.pmap`: the 3.596 um bin moves by -129.5 ppm and
  the 4.736 um bin by -63.7 ppm; with that one column masked, by -1.1 and +2.3 ppm [M, same file].
- **Does it change a result?** I don't know. HAT-P-30b's published points are likely unaffected; WASP-15b may have one point off.

## 14. Eureka! 1.4 and stcal 1.22.0: smaller defects

Two are sized on real spectra: the read-noise scaling and the MIRI gain lookup. Most are fixed on the Eureka!
development branch since 1.4 [I, as the search read the commits, `notes.md` "Outside reviews: public code and
issue trackers"; not re-read].

- **Read-noise variance scaled once:** `rate2count` multiplies the read-noise variance `v0` by the integration
  time once, where a variance needs its square (`eureka/S3_data_reduction/bright2flux.py:34-36`) [M, code read].
  The variance enters the optimal extraction. Upstream issue 902 is closed and the developers say `rate2count` now
  scales `v0` by t² [I, as the search read it].
  - Size on six detector spectra [E, `records/reduction_checks/error_budget/read_noise_scaling.py` and its log; from the
    Stage 4 spectra, with the cadence for t, so an upper limit]: the read-noise term Eureka! carries is 1/t of
    the true one. With it corrected, a column's error rises by 0.2 to 1.7 % on WASP-15b and HAT-P-12b
    (integrations of 41 and 28 s), 5 to 13 % on TOI-1130b (8 s) and 5 to 17 % on WASP-166b (3.6 s), most at
    the red end.
  - It moves no depth where the fit scales its errors to the scatter of the light curve.
- **Background rows one row further out above the trace:** Stage 3 sets `bg_y2` = trace + `bg_hw` + 1 and
  `bg_y1` = trace - `bg_hw` (`s3_reduce.py:390-391`), and the fit takes rows below `bg_y1` and above `bg_y2`
  (`background.py:226`): from h + 1 rows below the trace but h + 2 above it [M, code read]. Release 0.9 and the
  development branch use h + 1 on both sides [I, as the search read them].
- **Stage 4 binning with columns masked in some integrations:** each binned point is `np.ma.mean` over the
  columns unmasked in that integration (`s4_genLC.py:494-517`), so a column masked in a few integrations changes
  which columns are averaged there [M, code read]. Fixed upstream (38086f2f2d) [I].
- **Stage 4 outlier test skips the last column:** it slices `iwmin:iwmax`, so the column nearest `wave_max` is
  never tested (`S4_generate_lightcurves/outliers.py:26-30`) [M, code read]. Fixed upstream (34cf655601) [I].
- **A control-file `inst` line stops the 1.4 reader** ("dictionary changed size") [M,
  `records/reduction_checks/baseline_nircam/run_baseline.py:52-54`].
- **Row-by-row background in Stage 3 is broken in 1.4** (it runs before NaN and flagged pixels are masked; Eureka!
  issues 719 and 905; fix d77abf608c) [I, as the search read them]. It can be reached without asking for it:
  `bg_row_by_row True` in a Stage 1 file is carried into Stage 3 through the saved metadata
  (`S3_data_reduction/s3_meta.py:165` keeps an inherited value), every extracted spectrum then comes out NaN,
  and Stages 3-4 still finish without an error [M, WASP-39b F322W2, arm `glbs_rxr` of
  `records/reduction_checks/baseline_nircam/pilot_f322w2/`].
- **A scalar `gain` stops Stage 3 on MIRI:** `bright2flux.py:74` makes it a 0-dimensional array and line 118
  asks for a two-dimensional one, so the published MIRI control files with `gain 3.1` cannot run in 1.4 [M,
  code read; WASP-39b MIRI pilot, `records/reduction_checks/baseline_miri/pilot_w39/`].
- **Eureka!'s own gain lookup returns a different file from the one jwst used:** with no gain key on MIRI,
  Stage 3 converts with 5.5 e-/DN everywhere, while the images were made with a gain map of median 4.44
  (header `R_GAIN`, `jwst_miri_gain_0042`) [M, `logs/gain_weights_crds.log`, `compare_calints_seg2.log` of
  the same pilot]. Its lookup sends fewer header keywords than jwst does (`bright2flux.py:316-357`) [I for
  the cause]. Size on WASP-39b: errors about 12 % too small; depths differ by 0.8 ppm rms and at most 2 ppm
  between the two files in 5-10 um (`logs/step_crds.log`, `step_g42.log`).
- **Ramp weighting options other than the default do nothing:** `uniform`, `fixed`, `interpolated` and `custom`
  replace `calc_opt_sums` or `calc_power` in `stcal.ramp_fitting.ols_fit`
  (`S1_detector_processing/ramp_fitting.py:246-276`), and stcal 1.22.0 has neither function, so the replacement
  is never called and no error is raised [M, code read]. WASP-96b NRS1 with `uniform`: every bin depth equals the
  default run's [M, `records/reduction_checks/WASP-96b_checks/stage1_rerun/`]. A user of those options gets
  the default fit.

- **Does it change a result?** I don't know. Some error bars come out up to 17 % too small, which does not matter where the light-curve fit rescales them.

## 15. exoTEDRF

- **exoTEDRF 2.5.0, `OneOverFStep_int : 'run'` cannot run:** `run_stage2` passes `f277w=` to `OneOverFStep.run`
  (`stage2.py:1634-1638`), which hands it to `oneoverfstep_scale`, which has no such parameter
  (`stage1.py:2079-2082`; `run` forwards its extra keywords there, `:867-877`): a TypeError [M, the source of
  the 2.5.0 release read, not executed]. The 2.0.0 call has no `f277w`.
- **exoTEDRF 2.0.0, a failed stellar-model download counts as done:** Stage 3 fetches each model with
  `wget -q -O` and skips any file that exists (`utils.py` `download_stellar_spectra`), so a failed fetch leaves an
  empty file that a rerun takes as downloaded [M, code read].
- **exoTEDRF 2.0.0 to 2.5.0, the reset artefact is not masked in the last integration of a file:** NIRISS
  shows a band of bright rows that moves down one row per integration over the first 256 integrations.
  exoTEDRF masks it in a loop over `range(int_start, int_end)` on 1-based integration numbers, where `int_end`
  is the file's last integration, so that integration is skipped [M, code read: 2.0.0 `stage1.py:1032-1044`
  for the saved pixel flags and `:1254-1266` for the time-domain jump step; the same loop in `utils.py`
  `mask_reset_artifact` at upstream commit 5193e47, version 2.5.0].
  - Seen in the published record's flag files: about 7,300 to 8,000 fewer pixels are flagged at 0-based
    integrations 93, 187 and 253, the last of each of its files, than at their neighbours [M,
    `records/reduction_checks/baseline_soss/replica/logs/flags_vs_record_firstpass.csv`, column
    `flagged_record`]. Our own flags in that table are built with the same loop, so they show the code and
    are not a second measurement.
  - Size: not separated. Our jump step skips the mask at integrations 85 and 169 and the record's at 93 and
    187 [I, from the code and the file ends]. The median flux difference between the two runs at 85, 93
    and 187 is at the floor of the whole comparison. At 169 it is 1.5e-4 in order 2, but 169 is a file end
    of our run, and its neighbours 168 and 170, where no mask is skipped, hold the comparison's worst
    points [M, `logs/stage3_vs_record_where.csv` in the same folder]. So 1.5e-4 of one integration's flux
    is an upper limit, mixed with the jump step's file-end effect. Both runs read the same flag files in
    the 1/f step, so that site is not tested. The effect on a depth is not measured.
  - State: not reported upstream.
- **exoTEDRF 2.0.0 with jwst 1.12.5 (the software of the HAT-P-12b record) stops on the raw files MAST serves
  now:** exoTEDRF opens each file with `datamodels.open`, which returns the raw 16-bit model
  (`DATAMODL = Level1bModel`), and the superbias step then fails on an in-place subtraction (`UFuncTypeError`,
  float32 into uint16) [M, `records/reduction_checks/baseline_soss/replica/logs/probe_dtype.log`: the visit's
  third file and a sample, with results saved and not saved].
  - Every package of our environment has the record's version; only Python differs, 3.10.12 against 3.10.4
    (`records/reduction_checks/baseline_soss/env_baseline/pins_vs_record.csv`). So why the record's run did
    not stop is not known. Its raw files were an older archive product [I].
- **exoTEDRF's 96-row background model is 10 rows off:** the repository's `files/model_background96.npy` equals rows
  0-95 of its `model_background256.npy`, while SUBSTRIP96 reads full-frame rows 1803-1898, rows 10-105 of the
  256-row model (JDox subarray table; CRDS SUBSTRIP96 superbias SUBSTRT2 1803; its trace lies 10 rows below
  SUBSTRIP256's) [M, the files compared]. The STScI pipeline cuts rows 10-105 (jwst 2.0.1
  `background/background_sub_soss.py` `SUBSTRIP96_ROWSTART = 10`). Scaled on the same box, the two cuts differ by
  about 0.1-0.2 % of the background level, about 0.007 DN/s per pixel at Mayo et al.'s scale [M]: under 0.1 % of
  the transit depth for any trace brighter than 250 DN/s per column [E].

- **exoTEDRF 2.0.0, the box extraction adds the wrong lower pixel:** `do_box_extraction` sums whole pixels from row
  ceil(lower edge) and then adds the lower partial pixel from that same row, not from the row below (`stage3.py:715-727`)
  [M, code read; copying the rule reproduces our Stage 3 to 0.4 ppm]. Size on WASP-39b order 1: 23 ppm in the mean and 12
  ppm/um with a 25-row box, 1.6 ppm with 35 rows [M, `records/reduction_checks/paper_differences/wasp39b_soss/aperture/`].

- **exoTEDRF 2.0.0, the wavelength correction has the wrong sign:** Stage 3 cross-correlates the spectrum with a stellar
  model (`do_ccf`) and then subtracts the shift (`stage3.py:1043-1046`, `wave1d_o1 -= wave_shift`) where it should be
  added, so the label error doubles [M, each release's own function run on a model spectrum with a known error:
  labels 1 nm too blue end 2.01 nm off, 3 nm end 6.01 nm off]. Releases 2.1.0 and 2.3.0 have a rewritten `do_ccf` and add
  the shift; they leave 0.02-0.07 nm on the same tests. Record: `records/reduction_checks/paper_differences/wasp39b_soss/wavelength_sign/` (`sign.py`,
  `results/sign.txt`).
  - The one shift, found on order 1, is also applied to order 2 in full. It is an offset of the trace in pixels, so order 2, with pixels
    half as wide, needs about half [M, `results/all_visits.txt`]. 2.1.0 and 2.3.0 do the same (`stage3.py:1106`, `:1249`) [M, code read].
  - In a published record: Heinke et al. 2026's HAT-P-12b record carries it: a rerun of 2.0.0 that logs a shift of 0.19 nm gives the
    record's labels exactly, so they are 0.38 nm too red [M]. That is far below its R = 100 bins. Other papers that used 2.0.0 were not checked.

- **Does it change a result?** I don't know for most of these. The one published case traced, HAT-P-12b's wavelengths being 0.38 nm off, is far too small to matter.

## 16. NASA Exoplanet Archive spectra tables: `BANDWIDTH` has two meanings

- **What:** in 15 of the 65 tables on disk that fill the column, `BANDWIDTH` is half the spacing of the bin
  centres, a half width; in the others it equals the spacing, a full width. The half-width tables: WASP-94Ab
  5700_1-4, WASP-39b 4988_1 and 5078_1, TrES-4b 5676_2 (its 5676_1 is a full width), WASP-107b 5453_* and
  5534_1 [M, `records/reduction_checks/archive_bandwidth/bandwidth.py`, `bandwidth.log`].
- **Does it change a result?** I don't know of any result it changed. Anyone who reads the column as written would use bins half as wide.

## 17. Published WASP-166b spectrum: the posterior median with free limb darkening reads low in the red

- **Who:** Mayo et al. 2025, the Eureka! G395M reduction (Zenodo 14503925): every channel is fitted with u1 and
  u2 free and uniform in 0-1, and the table holds posterior medians.
- **What:** near 3-5 um the coefficients are close to zero, so the prior's edge cuts the posterior, and the
  median depth moves down. The shift grows with the noise, so it is larger in the red.
- **Proof:** a transit of known depth in the real residuals of four channels, 200 time-shifted draws each. The
  posterior median reads low by 3.1 ppm at 3.03 um, 8.6 at 3.74, 17.6 at 4.46 and 28.2 at 5.04 um (formal
  errors 1.8 to 3.8 ppm, lower limits since the draws are not independent); least squares with the same free
  coefficients returns the depth (+0.5, +0.0, -2.7, +2.7 ppm). With
  somewhat stronger limb darkening as the truth the median is still 5 to 25 ppm low [M,
  `records/reduction_checks/baseline_w166/ld_rule_test.log`]. An earlier run on all 128 channels with white
  noise gave the same pattern, and the real light curves show it (-3.7 to -23.9 ppm against least squares)
  [M, `offset_injection.log`, `offset_sampler.log`].
- **Limits:** our light curves and our sampler (emcee), not their files or their nested sampling; the
  transit is synthetic and the geometry is held at the published orbit. So it is shown for the published
  model and priors, not on the published run itself.
- **Does it change a result?** I don't know for their atmosphere (metallicity 37 times solar, C/O 0.28). Their spectrum is likely tilted by about 13 ppm per um, under half an error bar per point, shown with a test transit and not on their run.
- **Size of the tilt:** about -13 ppm/um over 2.9-5.2 um, against bin errors near 54 ppm.

## 18. ExoTiC-LD treats the coarse rows of its MPS-ATLAS grids as points, and takes one row for a narrow bin

- **Who:** ExoTiC-LD 3.2.1 (`exotic_ld/ld_computation.py`, `_integrate_I_mu`), the limb-darkening code that
  Eureka! 1.4 calls, with the MPS-ATLAS grids it ships.
- **What:** an MPS-ATLAS file has 1221 wavelength rows, and each is the mean intensity of one opacity interval
  (0.02 um wide from 3.2 to 6.4 um; Kostogryz et al. 2022, 2023). ExoTiC-LD keeps the rows strictly inside a
  bin and integrates between them as points, so the bin outside its first and last row is left out. With
  fewer than two rows it takes the row nearest the bin's centre, with no warning. A bin at R = 100 near 3 to
  5 um holds 1 to 4 rows; a row on a stellar hydrogen line then stands for the whole bin.
- **Proof:** a known answer made from a finely sampled model (a Stagger node, about 200 rows a bin) averaged
  over the MPS-ATLAS intervals, on the science bins of ten G395 visits. The depth error is 0.04 to 4.4 ppm
  rms per detector; the largest bin is 19.6 ppm (HAT-P-30b at 3.29 um, one row on Pfund delta, impact
  parameter 0.86). Of 564 science bins, 42 hold one row; of 961 bins on the published grids, 481 hold one and
  143 hold none [M, `records/reduction_checks/ld_grids/band_rows/`; `notes.md` "Limb darkening: model rows per
  band"]. An outside review recomputed the test by its own route and found the same sizes.
- **Limits:** the truth is a model, not a star, and the orbit is held fixed. Two other integrations lower the
  largest bin to 8 ppm, but one is worse in the SO2 band, so this is a limit of a coarse grid more than a
  wrong formula.
- **Does it change a result?** I don't know. Single points can be off by up to about 20 ppm, not measured on any published spectrum.
- **Which spectra carry it:** any published spectrum fitted with fixed ExoTiC-LD coefficients from MPS-ATLAS at
  R = 100 or finer.
- **NIRCam:** the same test on the 7 NIRCam visits gives at most 13.9 ppm on a science bin (WASP-80b F444W,
  0.28 of its error) and 28.3 ppm on a 0.015 um published bin [M,
  `records/reduction_checks/ld_grids/band_rows_nircam/`].
- **SOSS and MIRI LRS:** this term alone (each band integrated whole, against ExoTiC-LD's own integration of the Stagger node)
  reaches 0.55 of a bin error on the SOSS science bins [E] and 0.74 on the published SOSS bins, and 0.04 on MIRI
  LRS [M, `records/reduction_checks/ld_band_soss_miri/`]. SOSS also carries item 23.

## 19. Eureka! 1.4: the throughput extension for limb darkening is always on

- **Who:** Eureka! 1.4, `S4_generate_lightcurves/generate_LD.py`.
- **What:** before computing limb-darkening coefficients, Eureka! extends ExoTiC-LD's throughput curve with a
  polynomial "if needed": to the red for NIRCam F444W (to 5.045 um; the shipped curve ends at 4.998 um) and to
  the blue for NIRSpec G395H (to 2.733 um; the shipped curve starts at 2.870 um). The test compares the band
  edges, already converted to angstroms, with the throughput edge divided by 1e4 (um), so it is always true.
  Every G395H and F444W reduction therefore uses the extended curve as a custom throughput.
- **Proof:** read in the installed source. Coefficients computed both ways for four G395H bands and three F444W
  bands inside the shipped range are identical (difference 0) [M,
  `records/reduction_checks/ld_grids/band_rows_nircam/throughput_extension.py`, `logs/throughput_extension.log`].
- **Does it change a result?** No. The numbers come out identical.
- **Why:** inside the shipped range the curve is unchanged, and a band past the shipped edge gets the polynomial,
  which is what the extension is for.

## 20. Eureka! 1.4: a column with one masked integration escapes the Stage 4 column test

- **Who:** Eureka! 1.4, `S4_generate_lightcurves/outliers.py` (`mad_sigma`, the test that masks noisy columns).
- **What:** the normalized light curves are filled with NaN where masked, and the scatter of each column is
  `np.ma.median(np.ma.abs(np.ma.ediff1d(...)))` of that plain array, which is NaN if any value is NaN. Columns with
  a NaN scatter are then left out of both outlier tests, so a column with one masked integration is never masked,
  however noisy.
- **Proof:** read in the installed source; the statistic of a 500-point series with one NaN is NaN [M].
- **Does it change a result?** I don't know of any published result it changes.
- **When it bites:** a reduction whose Stage 3 masks single integrations of a column loses the column test there;
  one that masks columns whole does not.

## 21. CRDS NIRCam grism wavelength maps before September 2023

- **Who:** the NIRCam grism `specwcs` reference files operational until 2023-08-24 (0060 for F322W2, 0059 for
  F444W), ground-based linear maps; replaced by 0176 and 0190 on 2023-09-08 (jwst_1123) [M, CRDS history].
- **What:** at the same detector column, old minus new is -47.5 to +4.6 nm in F322W2 (largest at the blue end)
  and -0.1 to +26.4 nm in F444W (largest at the red end) [M]. Zhang et al. 2025 report the error (about 30 nm,
  from the JWST Help Desk); Ahrer et al. 2023 report about 50 nm at the blue end.
- **Proof:** `records/reduction_checks/nircam_wavelength/` (`crds_specwcs_history.log`, `nircam_wavelength.log`);
  SPARTA's two hard-coded maps match the old and new files to 0.4 and 0.15 nm [M].
- **Does it change a result?** I don't know whether Xue et al.'s C/O (0.11) or metallicity (3 times solar) moves. One point of their spectrum is likely off by up to 89 ppm (2 error bars).
- **Which spectrum:** Xue et al. 2024's HD 209458b spectrum appears to be on the old map [I], which moves its bins by
  up to 1.24 bin widths, up to 89 ppm (2.1 errors) in one F322W2 bin.

## 23. ExoTiC-LD integrates a band only between its first and last throughput samples and model rows

- **Who:** ExoTiC-LD 3.2.1 (`exotic_ld/ld_computation.py`, `_integrate_I_mu`, lines 600-694), the
  limb-darkening code that Eureka! 1.4 calls.
- **What:** the throughput and the stellar model are each interpolated from their samples strictly inside the
  band, with zero outside them (`interp1d(..., fill_value=0.)`, lines 647 and 671), so the band beyond the first
  and last throughput sample, and beyond the first and last model row, is left out, with no warning. With fewer
  than two inside, the one nearest the band's centre is used over the whole band [M, code read]. The shipped JWST
  throughput files have 500 samples each, 12.6 A apart (SOSS order 2) to 177.6 A (MIRI LRS) [M], and the
  MPS-ATLAS rows are 20 A apart below 1.0 um. The 0.850-0.859 um SOSS order-1 science bin holds two throughput
  samples, and only 37.4 % of it is integrated; the least on a SOSS science bin is 19 %, on a published SOSS bin
  13 % [M, `records/reduction_checks/ld_band_soss_miri/step_repair/logs/soss_ld_check.csv`, `frac_used`].
- **Proof:** against the same MPS-ATLAS model integrated exactly over each bin (each row held over its own
  interval, the throughput linear on its whole file), turned into a depth error on each visit's window: up to
  +86.7 ppm, 1.42 bin errors [E, a published error scaled to the bin], in the SOSS science bin at 0.854 um
  (WASP-107b, Ca II); 43 of 859 SOSS science bins and 53 of 1051 published SOSS bins over 0.1 of their error.
  MIRI LRS: at most 0.036 of a bin error [M, `records/reduction_checks/ld_band_soss_miri/step_repair/`;
  `notes.md` "Limb darkening: model rows per band on the SOSS and MIRI LRS bins"].
- **Does it change a result?** I don't know. Points in narrow SOSS bins can be off by up to about 87 ppm (1.4 error bars), not measured on any published spectrum.
- **Which spectra carry it:** any published SOSS spectrum fitted with fixed ExoTiC-LD coefficients on narrow bins.

## 25. Published WASP-96b NRS1 tables: a constant offset

- **Who:** Radica et al. 2026 (arXiv:2604.05049), the exoTEDRF reduction, Zenodo 17065171.
- **What:** the NRS1 R300 table (and its R100) sits 70.02 ppm above the paper's R300 comparison figure, constant to
  0.015 ppm, and 62 +- 16 ppm above the record's own NRS1 light curves refitted with the paper's orbit and limb
  darkening [M, `records/reduction_checks/WASP-96b_checks/offsets_trace/`]. NRS2 agrees with both.
- **Does it change a result?** No. The paper's atmosphere fits let each detector shift freely.

## 26. Eureka! 1.4: the column test runs before `mask_columns`

- **What:** `s4_genLC.py` lines 345-358 call `get_outliers` on the Stage 3 mask; only then (lines 361-369) are the
  `mask_columns` columns masked. Masked columns still enter the test's mean light curve, running median and clip
  width. Eureka! main is the same [I, code read].
- **How big** [M, all 52 Stage 4 runs on disk with masks, `records/reduction_checks/column_test_order/`]: with the
  published SOSS masks (WASP-39b, WASP-96b) the flagged columns are the same either way and a full Stage 4 pair is
  identical. With static-flag columns masked first, 6 of 46 runs flag 1-3 more columns: bins move -4
  to +10 ppm, at most 0.51 of a bin error (HD 189733b F322W2, 3.27-3.31 um, least-squares error), white light 0.03.
- **Does it change a result?** I don't know of any published result it changes. In tests, a point moves by half an error bar at most.

## 27. batman 2.5.1: a big-endian time array gives a wrong light curve

- **Who:** batman 2.5.1 (`batman.TransitModel`), with numpy 1.26.4.
- **What:** given a time array of big-endian float64 (`>f8`, the byte order of FITS and HDF5 files), batman
  returns a wrong light curve and raises no error. The same times in native order give the right one. Arithmetic
  with a float returns native order, but `np.ma.masked_array` and `np.ma.masked_where` keep `>f8` [M].
- **How big:** on a WASP-39b-like transit (Rp/R* 0.1457, a/R* 11.39, i 87.32 deg, quadratic 0.2, 0.2), the
  largest difference between the two light curves is 0.0227 in flux (22,694 ppm) [M,
  `records/reduction_checks/batman_byte_order/` (`repro.py`, `repro.log`)].
- **Does it change a result?** I don't know of any affected result. A fit that hits it would be badly wrong, by up to 2 % in flux.
- **Who is exposed:** code that reads FITS or HDF5 time directly into batman. Eureka! 1.4 is not: it hands batman
  native float64.

## 28. Eureka! 1.4: the Stage 1 bias is smoothed inside each raw file

- **Who:** Eureka! 1.4 Stage 1, `bias_correction smooth` (`S1_detector_processing/bias_sub.py` lines 72-75,
  `lib/smooth.py`), at a window of 30.
- **What:** the group-1 bias scale factor of each integration is smoothed with a Hanning window of 30 whose ends
  are reflected, inside each raw file. About 13 integrations on each side of a file edge therefore carry an
  extrapolated bias, and their values depend on where the archive cut the visit into files. `smooth()` also
  shifts a series by half an integration [M, code read and `smooth_edges.log`]. It is the main cause, shown on a
  stand-in, of the steps at file boundaries of the WASP-15b re-cut test: 4 to 31 ppm, under every cosmic-ray rule,
  larger than the 95th percentile of the steps away from the boundaries in 30 of 32 rows (`notes.md` "Cosmic-ray
  rule, re-cut test").
- **How big** [M, `records/reduction_checks/file_boundaries/` (`scripts/`, `logs/`), on a stand-in: 120
  WASP-166b G395M NRS1 integrations cut as one file, 60+60 and 40+40+40, jump step held to two-point]: the
  aperture white light changes by 14.7 ppm rms (halves) and 12.1 ppm rms (thirds), up to +-26 and +-44 ppm,
  inside 13 integrations of each cut; 3.3 ppm or less elsewhere. With `bias_correction None` it is 1 ppm. On
  HAT-P-30b's real scale-factor tables, per-file and whole-visit smoothing differ only within 13 integrations of
  each edge, by 1.0-3.3e-3 against a raw scatter of 4-5e-3. Stage 3 with `nfiles 1` adds per-file white levels
  of 3 ppm or less while the group-level background is on; with both Stage 1 steps off, optimal extraction per
  file gives larger levels (up to 73 ppm), from a step not pinned.
- **Does it change a result?** No. In a test on a stand-in file, transit depths move by 2 ppm or less and single points by a few ppm (13 at most).
- **Effect on depths:** a transient of this size moves the white depth by 0.2-0.3 ppm and bins by 1.9-3.0 ppm rms
  (largest 12.8 ppm).

## 29. Chubb et al. 2026, HD 209458b MIRI LRS: the main spectrum's branch is mislabelled

- **Who:** Chubb et al. 2026 (arXiv:2606.00177), HD 209458b MIRI LRS 2667/51, Fig. 3 and Sec. 3.3, against their
  released spectra (Zenodo 20089901).
- **What:** Fig. 3 swaps spec2 and spec3 against the numbering of the released table and Figs. 4 and 11. Its
  caption makes the main spectrum (L3, column 3 of the released table) a 2,000-integration cut with a
  linear-plus-exponential baseline. The record says otherwise [M]: the netCDF light curves (first and last groups
  masked) start at integration 2000, fit exponential terms and give column 2 exactly; cut at 10,000 with a linear
  baseline they give column 4 to 2.8 ppm, and Fig. 11 matches the Eureka! reduction (first and last groups, 10,000,
  linear) to L4. L3 sits on column 3 in Fig. 11, and the quoted 92 ppm is column 3's mean error (column 2: 98 ppm).
  So column 3 is the last-group-masked, short-baseline branch with a linear baseline (Fig. 3's spec2); that its cut
  is 10,000 rests on Sec. 3.3 ("short cutting 10,000") [I: no released file holds those light curves]. The printed
  ramp equation also differs from the one their files use (notation only). Records:
  `records/reduction_checks/miri_pass_bar_traces/hd209458b/`.
- **How big:** on our light curves in least squares with their orbit and limb darkening, the bar's median against
  column 3 is 0.56 with the 2,000 cut and 0.19 with the 10,000 cut (`cut_scan.log`).
- **Does it change a result?** No. Their spectrum and results stand; only the description is wrong, so someone following the text gets a different spectrum.

## 30. Beatty et al. 2024, GJ 3470b NIRCam: Table 3's offset is described both ways

- **Who:** Beatty et al. 2024 (arXiv:2406.04450), GJ 3470b F322W2 Table 3 (MRT `apjlad55e9t3_mrt.txt`).
- **What:** App. B.2 says the F322W2 depths in Table 3 are not shifted by the 163 ppm offset; the table's note and
  the depths themselves show they are: Table 3 minus Table 4 over the 3.89-3.95 um overlap is +2 +- 40 ppm [M,
  `records/reduction_checks/GJ3470b_checks/f322w2_slope/logs/s0_tables.log`]. The stellar parameters used for the
  limb darkening are cited as Kosiarek et al. 2019 in one place and Awiphan et al. 2016 in another.
- **Also, F444W (no effect on the published spectrum):** App. B.2 lists the orbital period twice and leaves out
  the inclination. Their Eureka! fit file holds an orbit (a/R* 13.495, i 88.47, omega 53.65) that differs from
  Table 2 (14.05, 88.7, 347) with the same e cos omega, perhaps a best-fit point rather than the medians; it moves
  the slope against ours by -0.2 ppm/um. Their limb-darkening file holds its end rows constant [M,
  `records/reduction_checks/GJ3470b_checks/f444w_slope/logs/summary.log`].
- **Also, Fig. 7's caption:** it says the curves are smoothed over 3 points; the F444W Pegasus curve is a 7-point running mean of
  Table 4 (rms 0.004 ppm against 36 ppm for 3 points; 66 plotted points from 72 bins) [M,
  `records/reduction_checks/paper_differences/gj3470b/`]. Display only.
- **Also, Fig. 2 and Table 3 differ:** the F322W2 points drawn between 3.50 and 3.80 um lie 20.4 +- 0.4 ppm below Table 3 (the 6 of
  its 20 bins whose markers can be read), while the 29 readable points elsewhere agree to -0.1 +- 0.4 ppm. The table or
  the figure comes from another version of the spectrum; which one is final is not stated [M,
  `records/reduction_checks/paper_differences/gj3470b/jwst1102/results/digitize_nicecomp.txt`].
- **How big:** 163 ppm, a constant.
- **Does it change a result?** No. It is a constant 163 ppm, which any fit with a free offset removes.

## 31. Ashtari et al. 2026, HAT-P-1b G395H: limb darkening stated two ways

- **Who:** Ashtari et al. 2026 (AJ 172, 275; arXiv:2608.28538), HAT-P-1b NIRSpec G395H (program 5924); the
  journal's data behind Figure 2 (`data/published_spectra/raw/aj172_275_HAT-P-1b/`).
- **What:** Sec. 2.4 says the MPS-ATLAS set 2 limb-darkening coefficients are "applied as priors" (no width
  given), while the Fig. A2 caption says they are "fitted freely ... U(0, 1)" and that no model grid constrains them
  [M, `records/planet_papers/pdf/ashtari26.txt:285`, `:2179-2181`].
- **How big:** fitted freely on our light curves the depth errors are 1.2-1.9 times theirs, against 1.05 with fixed
  coefficients, so their table reads as a fixed or tight-prior fit [I;
  `records/reduction_checks/HAT-P-1b_checks/nrs2_slope/logs/`].
- **Does it change a result?** No. Only the description of the fit is wrong, in one of the two places.

## 32. Ashtari et al. 2026, HAT-P-1b G395H: the FIREFLy columns of the journal table

- **Who:** Ashtari et al. 2026 (AJ 172, 275; arXiv:2608.28538), the data behind Figure 2
  (`data/published_spectra/raw/aj172_275_HAT-P-1b/dbf2.txt`), FIREFLy columns.
- **What:** every NRS2 FIREFLy error (65 of 65) and 29 of 41 NRS1 errors equal the Eureka! lower error exactly,
  against 3 and 11 for the Tswift errors [M]. Past 4.45 um the FIREFLy depths match the Eureka! depths one bin
  bluer: the scatter of FIREFLy minus Eureka! is 127.8 ppm in the same bin and 57.5 ppm with FIREFLy one bin
  redder, while blueward of 4.44 um it is 22.3 ppm in the same bin and 86.6 ppm shifted [M]. The change sits at the
  two 30 nm bins at 4.418 and 4.448 um. Record: `records/reduction_checks/HAT-P-1b_checks/firefly_table/`.
- **How big:** FIREFLy errors replaced by another reduction's; FIREFLy depths past 4.45 um about one 20 nm bin
  off in wavelength [I from the scatter].
- **Does it change a result?** No for their atmosphere results, which use the Eureka! spectrum. The published FIREFLy column cannot be used to confirm it.

## 33. Xue et al. 2024, HD 209458b NIRCam: the F444W readout pattern

- **Who:** Xue et al. 2024 (ApJL 963, L5), Sec. 2 (`records/planet_papers/pdf/xue24_hd209.txt:166`).
- **What:** the paper says both visits used BRIGHT2. The raw headers of all 10 F444W files say BRIGHT1 (NFRAMES 1,
  GROUPGAP 1, 6 groups); the 13 F322W2 files say BRIGHT2 (NFRAMES 2, GROUPGAP 0, 4 groups) [M,
  `records/reduction_checks/HD209458b_checks/readout_pattern/`].
- **How big:** a wrong description of the observation.
- **Does it change a result?** No sign of it. Their code reads the setting from the data files.

## 34. exoTEDRF 2.3.0: the Stage 3 light-curve clip makes transits shallower

- **Who:** exoTEDRF 2.3.0, `stage3.py:1109` (NIRSpec box extraction), which calls
  `utils.sigma_clip_lightcurves(flux, window=11, thresh=3)` before the spectra are written; the WASP-96b G395H
  light curves of Radica et al. 2026 (Zenodo 17065171).
- **What:** the clip compares every pixel light curve with an 11-integration running median and replaces points
  beyond 3 sigma with that median. On a transit the median lags the curve at the contacts, and for the last 5
  integrations it is one value, the median of integrations 135-145, which include egress (`utils.py:1597-1598`). It
  replaces real points near egress and at the end of the visit with lower ones, so the baseline after the transit
  falls and the fitted transit is shallower. Release 2.5.0 calls it at 10 sigma.
- **Evidence [M, `records/reduction_checks/WASP-96b_checks/exotedrf_clip/`]:** 3.8 % of the pixels of the Zenodo light curves repeat a neighbour's value exactly;
  unclipped reductions have at most 0.04 %, and the clip replayed on them gives 3.6 %. Replayed on our curves it
  makes the white transit 90 (NRS1) and 109 ppm (NRS2) shallower (`out/clip_replay_nrs*.log`). exoTEDRF 2.3.0 run
  end to end from raw data (median spectra correlate with the record's at 0.99983 and 0.99998) gives +120 and
  +141 ppm against the paper unclipped and +24 and +58 clipped, its clip replaces 42-44 % of the record's repeated
  pixels (50 % is the ceiling, chance 2 %), and it reproduces the record's low residuals after egress (NRS1 -23
  against -30, NRS2 -98 against -97 ppm) and in the last 5 integrations (-75 against -76, -170 against -176 ppm)
  (`out/clip_replay_t230_nrs*.log`). Masking the repeated pixels and the reset-artifact crossings brings our
  curves to -7 +- 17 and -15 +- 19 ppm of the record's; the same mask shifted 25 integrations leaves +124 and +131.
- **How big:** about 96 of the 120 ppm (NRS1) and 83 of the 141 ppm (NRS2) by which the record's transits are
  shallower than an unclipped reduction, 0.4-0.5 of a bin error on average. It is not the same in every bin: the
  change scatters by 103 (NRS1) and 128 ppm (NRS2) from bin to bin, and 16 of 75 and 22 of 90 bins deepen (an
  outside review's replay; a cruder fit of ours also finds large scatter and 12 and 22 deepening bins) [M].
- **Does it change a result?** Likely not for the conclusions: the paper says they still hold when refit with its other spectra, including a G395H one without this clip. The clip makes its G395H transits about half an error bar too shallow, and I don't know how far that alone moves the retrieved numbers.
- **The paper's fits and the rest of the gap:** the retrievals fit free offsets, which absorb the mean but not the
  bin-to-bin scatter; the paper reports that its inferences still hold on its alternate NAMELESS NIRISS and Eureka!
  NIRSpec spectra (`records/planet_papers/pdf/radica26.pdf`). The rest of the shallowness, +24 and +55 ppm, sits where
  the reset artifact crosses the extraction box; it depends on how the time-domain jump step treats the artifact, and
  the release that did it is not settled ("WASP-96b G395H offsets" in `notes.md`). The paper's Eureka! spectrum agrees
  with its exoTEDRF one on average and does not use this clip. It does not carry the clip's bin-by-bin signature
  (correlation -0.05 and +0.05, against 0.90 and 0.86 for the exoTEDRF tables, an outside review [M]), so its
  shallowness has another cause: its points equal ours minus a flat 110 (NRS1) and 128 ppm (NRS2), most likely a shift
  made when plotting, which is not demonstrated (`notes.md` "WASP-96b G395H offsets").

## 35. Feinstein et al. 2023, WASP-39b NIRISS SOSS: the box spectrum is extracted off the trace

- **What:** the Methods say the measured centroids "match to within a pixel" with the CRDS reference trace
  (spectrace 0023), so `soss_transform` is fixed to [0, 0, 0] and a 25-pixel box is used. The reference trace is up to 1.64 rows
  from the measured one in order 1, past 2 um, and 0.52 in order 2.
- **Evidence [M, `records/reduction_checks/paper_differences/wasp39b_soss/aperture/`; an outside review recomputed it]:** their own
  median frame summed over 25 rows on the reference trace returns their box flux to 0.035 %; on their published trace it misses by 0.21 % in the
  median and by 1.8 % at 2.76 um.
- **How big:** moving the box to their measured trace changes order 1 by about -10 ppm in the mean and -38 ppm past 2.07 um, by emulation
  on our images [E]. It makes most of the slope between their box spectrum and ours (`notes.md`, "A common depth shift of NIRCam
  and SOSS against published reductions").
- **Does it change a result?** No. The paper's atmosphere results use another reduction.

## 36. Powell et al. 2024, WASP-39b MIRI LRS: steady signal left under the trace

- **What:** Eureka! and SPARTA subtract one value per row, the mean of the side columns; Tiberius subtracts a straight line
  and applies no flat field. In blank-sky exposures the signal under the trace is 0.7-1.2 % above the side columns' mean, in
  proportion to the sky. It stays under the star and does not dim in transit, so the depths come out too small. What makes
  the excess is not known.
- **Evidence [M, `records/reduction_checks/paper_differences/wasp39b_miri_sky/`; `second_check/` is an independent repeat with its own code]:**
  - The record's own background images (Extended Data Fig. 1) are constant across the columns of every row (Eureka!, SPARTA) or a straight
    line to 1e-7 (Tiberius). None holds the shape of the sky.
  - A plain ten-column extraction of the raw data matches the level of their Eureka! light curves to 0.02 % with 0.025 % scatter over 5-10 um.
    With the excess removed the scatter is 0.6 %. The code cuts ten columns where the text reads as eleven.
  - The visit's own background exposure gives the same sizes as the other blanks.
  - Star on: the measured depth falls away from the trace. The steady light that needs is 1.21 +- 0.12 of the blanks' value at 6-10 um
    (0.92 +- 0.10 with the trace position and width fitted too; honest errors about +- 0.2). It says nothing at 5-6 um.
- **How big:** depth to add, in ppm, at 5-6, 6-7, 7-8, 8-9 and 9-10 um [M; the errors are the scatter of single blanks and are shared between bins]:

| Reduction | First measurement | Independent repeat | Shown |
| --- | --- | --- | --- |
| Eureka! | 42, 85, 132, 217, 265 | 35+-8, 83+-15, 124+-23, 216+-29, 255+-60 | 5-10 um |
| SPARTA | 44, 90, 134, 221, 263 | 37+-9, 87+-15, 129+-24, 221+-30, 258+-60 | 5-10 um |
| Tiberius | 26, 21, 68, 148, 263 | 17+-7, 10+-16, 58+-23, 131+-36, 244+-67 | 8-10 um; likely at 7-8, not shown below |

- **Limits:** ramps under about 20 groups show the opposite sign, so part of the excess is the detector settling. It is stable at 80-144
  groups (this visit has 100), but how it settles under a bright star is not measured. The shape of the excess is not confirmed with the star on.
- **Does it change a result?** Not for the SO2 detection, as far as checked: the correction does not weaken it. I don't know whether the SO2 amount changes, since the atmosphere fits have not been redone.
- **Against the atmosphere:** each shift is at most about one published bin error (0.9 Eureka!, 1.1 SPARTA, 0.65
  Tiberius). Against the record's two models, with and without SO2, at a free offset and no refit, the correction moves
  chi-square toward SO2 in all three; with a free slope the preference is weak with or without it. The significance
  and the abundance need the retrievals.

## 37. CRDS NIRISS SOSS wavelength maps: wrong shape at the red end of order 1

- **What:** `jwst_niriss_wavemap_0022.fits` (SUBSTRIP256) and `_0020` (SUBSTRIP96) are one degree-4 polynomial in detector column (residual 0.002 nm) fitted to
  one A1V star, BD+60 1753 (file history, July 2022). After one free constant per visit the labels are 0.5-0.9 nm too blue at 2.15-2.30 um and
  1.2-1.5 nm at 2.30-2.60 um. A tool that adds one constant per visit, such as exoTEDRF, cannot remove it.
- **Evidence [M, `records/reduction_checks/soss_red_end/`]:**
  - Correlating the out-of-transit spectra of five stars (4400-6000 K; WASP-39b, WASP-96b, WASP-107b, WASP-166b, TOI-1130b hosts) with models gives the same shape on each, to
    0.05-0.15 nm redward of 2.1 um.
  - It is not the models' CO bands: BT-Settl, PHOENIX-ACES and an observed solar atlas agree to 0.05-0.09 nm, and hydrogen lines of A stars, which have no CO, ask for the
    same sign and size (Brackett gamma +0.7 to +1.0 +- 0.23 nm; two Pfund lines about +1.3 +- 0.4, weak, with one outlying star).
  - A degree-5 correction from four stars takes the fifth's rms from 0.56 to 0.09 nm. The host of HAT-P-12b, a sixth star not used in the curve, falls from 0.52 to 0.09 nm. PASTASOSS, a separate fit to the same star, removes about half.
- **Cause [I]:** the calibration star's strong lines end at 2.17 um, and degree 4 is too low.
- **Who carries it:** the ERS WASP-39b stellar spectra of supreme-SPOON and nirHiss (shown); WASP-17b supreme-SPOON, Barat et al. (TOI-1130b) and Carter et al. (WASP-39b), whose labels match this map to
  about 0.01 nm. WASP-17b Ahsoka uses PASTASOSS.
- **Does it change a result?** No at the resolution tested: no point moves by as much as one error bar. I don't know for higher-resolution tables.
- **At R = 100:** the largest change in any order 1 bin of six visits is 0.89 of its error, and the mean change past
  2.14 um is under 7 ppm.
- **Limits:** no line list of a second standard star redward of 2.2 um yet, and nothing measured past 2.57 um.
