# JWST reduction audit and proposed Eureka! recipes

**Read-only review completed. No project files were changed.** I checked the existing G395 recipe, the survey rules, the locally installed Eureka! 1.4 and `jwst` 2.0.1 source, the available paper texts, published data products, and additional literature.

My principal recommendation is to use **two instrument-specific extraction recipes and retain the existing survey's common light-curve fitting framework**. There is good published precedent for that approach. The largest departures from the literature will be the treatment of detector settling in Kepler-12b and HD 189733b, and the treatment of occulted spots in WASP-80b F444W.

There are also three particularly useful findings for implementation.

- **WASP-39b PRISM:** use the unsaturated red spectrum for science. Carter et al. explicitly reconsidered the initial ERS saturation recovery and recommended excluding the affected data.
- **WASP-80b:** both grisms now have a published reduction, including a Eureka! analysis. The F444W observation contains a spot crossing. The previous F322W2 observation does not show one.
- **Eureka! defaults require interpretation.** I found several differences between the published methodological descriptions and what the current ECF settings actually implement, particularly background subtraction, saturation flags, and row-by-row correction.

---

# 1. Literature and data-set inventory

## 1.1 Primary sources checked

I use the following abbreviations throughout the report. Each identifies a paper whose relevant text I checked. Several are recent preprints.

| ID | Paper | Relevant sections |
|---|---|---|
| **R23** | [Rustamkulov et al. 2023, arXiv:2211.10487](https://arxiv.org/abs/2211.10487), Nature 614, 659 | Methods, Data Reduction, individual pipeline subsections, Table 2, Fig. 6 |
| **A23** | [Ahrer et al. 2023, arXiv:2211.10489](https://arxiv.org/abs/2211.10489), Nature 614, 653 | Methods, Long-Wavelength Reduction, Long-Wavelength Light Curve Fitting, Extended Data Tables 2–3 |
| **C24** | [Carter et al. 2024, arXiv:2407.13893](https://arxiv.org/abs/2407.13893), Nature Astronomy 8, 1008 | Methods, Data Reduction, White Light Curve Analysis, Wavelength Binning Scheme, Spectrophotometric Light Curve Fitting, NIRSpec PRISM Saturation |
| **S24** | [Sarkar et al. 2024, arXiv:2405.06737](https://arxiv.org/html/2405.06737v1) | §§4.1–4.4, 5.1, Table 5 |
| **E24** | [Espinoza et al. 2024, arXiv:2407.10294](https://arxiv.org/html/2407.10294v1) | Methods, Dataset and Data analysis |
| **K26** | [Holmberg et al. 2026, arXiv:2611.41912](https://arxiv.org/abs/2611.41912), Kepler-12b | §§2, 2.1, 2.2, 2.4, Appendices B–D, Data Availability |
| **G26** | [Guzmán Caloca et al. 2026, arXiv:2608.16990](https://arxiv.org/abs/2608.16990), HATS-6b | §§2, 3.2–3.4, Fig. 2 |
| **T26** | [Cañas et al. 2026, arXiv:2502.06966v3](https://arxiv.org/abs/2502.06966), TOI-5205b | Appendices A.1, A.3, A.4 |
| **L26** | [Alam et al. 2026, arXiv:2610.32746](https://arxiv.org/pdf/2610.32746), STScI technical report JWST-STScI-009489 | §§2.1–2.3, 3.1.2, 3.2.2, Table 1 |
| **X24** | [Xue et al. 2024, arXiv:2310.03245v2](https://arxiv.org/html/2310.03245v2), HD 209458b | §§2, 6, Figs. 1 and 6 |
| **M26** | [Maguire et al. 2026, arXiv:2609.16834](https://arxiv.org/html/2609.16834v1), HD 209458b | §§II.1.1–II.1.2, II.2, III.1–III.2, Appendix A |
| **F24** | [Fu et al. 2024, arXiv:2407.06163](https://arxiv.org/abs/2407.06163), HD 189733b | Methods, Data analysis A–D, SW channel photometric observations, Extended Data Figs. 5–6 |
| **Z25** | [Zhang et al. 2025, arXiv:2410.22398](https://arxiv.org/pdf/2410.22398), HD 189733b | §§2–3, Table 1, Fig. 3 |
| **B23** | [Bell et al. 2023, arXiv:2309.04042](https://arxiv.org/abs/2309.04042), WASP-80b | Methods, Data Reduction, Lightcurve Fitting, comparison of reductions, Figs. 2–3 |
| **W26** | [Triantafillides et al. 2026, arXiv:2604.13168v3](https://arxiv.org/html/2604.13168v3), WASP-80b | §§3.1–3.3, 3.5–3.7, Figs. 2, 5, 6 and 10 |
| **H26** | [Claringbold et al. 2026, arXiv:2601.13104](https://arxiv.org/abs/2601.13104), HAT-P-30b | §§3.1.1–3.1.2, existing BOWIE-ALIGN reference |

For K26, G26 and T26, I checked the saved full texts under `planets/literature/pdf/`. The especially useful local copies of R23, B23, F24 and X24 are actually under `checks/sampler/priors/review/fetched/`.

The suggested `planets/literature/pdf/hd189.txt` is Finnerty et al., on ground-based high-resolution spectroscopy. It is not the JWST reduction paper.

## 1.2 Which visits have been reduced?

| Planet | Program/observation | Mode | Published reductions located | Eureka! used? |
|---|---|---|---|---|
| WASP-39b | 1366/4 | PRISM | R23 FIREFLy, tshirt, Eureka!+ExoTEP, Tiberius. C24 homogeneous reanalysis. S24 JexoPipe. E24 asymmetric transit analysis. L26 ExoTiC-JEDI diagnostics | **Yes** |
| Kepler-12b | 3969/1 | PRISM | K26 JExoRES, first visit | No |
| Kepler-12b | 3969/5 | PRISM | K26 JExoRES, second visit | No |
| HATS-72b | 5924/10 | PRISM | No published transmission reduction located | No identified analysis |
| WASP-6b | 5924/16 | PRISM | L26 ExoTiC-JEDI systematic-slope study of program 5924. No published transmission spectrum located | No identified Eureka! analysis |
| WASP-39b | 1366/2 | F322W2 | A23 Eureka!, HANSOLO, tshirt, chromatic-fitting. C24 reanalysis | **Yes** |
| HD 189733b | 1633/4 | F322W2 | F24 four reductions, including SPARTA and Eureka!. Z25 updated SPARTA | **Yes** |
| HD 189733b | 1633/5 | F444W | Same | **Yes** |
| HD 209458b | 1274/2 | F322W2 | X24 Eureka! and SPARTA. M26 Eureka! and Tiberius | **Yes** |
| HD 209458b | 1274/3 | F444W | Same | **Yes** |
| WASP-80b | 1185/2 | F322W2 | B23 Eureka! and tshirt. W26 Pegasus, Eureka!, tshirt | **Yes** |
| WASP-80b | 1185/103 | F444W | W26 Pegasus, Eureka!, tshirt | **Yes** |

The WASP-6b paper [arXiv:2411.07861](https://arxiv.org/abs/2411.07861), abstract, investigates *synthetic* JWST observations. It cannot serve as the measured spectrum.

For program 5924, the [public observing program](https://www.stsci.edu/jwst/phase2-public/5924.pdf), observations 10 and 16, specifies:

| Target | Subarray | Readout | Groups | Integrations |
|---|---|---|---:|---:|
| HATS-72b | SUB512 | NRSRAPID | 3 | 23,585 |
| WASP-6b | SUB512 | NRSRAPID | 4 | 19,400 |

These are planned configurations. I did not inspect the delivered `uncal` headers. The program lists both observations 11 and 16 for WASP-6b, and L26 identifies the program without specifying the observation number. Consequently I cannot independently establish that L26 used precisely observation 16.

## 1.3 Public control files and data archives

There is substantially less public availability of exact controls than of spectra.

| Reduction | Public resources I could establish | ECF/EPF status |
|---|---|---|
| R23 WASP-39b PRISM | [Zenodo 7388032](https://zenodo.org/records/7388032), `W39_PRISM_data.zip`, 284.9 MB | Archive verified. Its internal listing was inaccessible. No exact S1–3 ECF independently verified |
| A23 WASP-39b F322W2 | [Zenodo 7101283](https://zenodo.org/records/7101283) | Inspected file listing. Light curves, spectra and models. No ECF/EPF in the listing |
| C24 WASP-39b | [Zenodo 10161743](https://zenodo.org/records/10161743) | **Stage 4 ECFs confirmed**, for both PRISM and F322W2, at multiple resolutions. No corresponding S1–3 or S5 EPFs located |
| K26 Kepler-12b | [OSF T654A](https://doi.org/10.17605/OSF.IO/T654A), explicitly cited in Data Availability | JExoRES. OSF contents could not be inspected |
| X24 HD 209458b | [Zenodo 10557924](https://doi.org/10.5281/zenodo.10557924) identified through §6 and bibliography | Could not verify archive contents or controls |
| M26 HD 209458b | Paper and appendix | No public ECF/EPF located |
| F24 HD 189733b | [Zenodo 11459715](https://zenodo.org/records/11459715) specified in Data Availability | Spectrum, white curve and models stated. Exact controls unverified |
| Z25 HD 189733b | [SPARTA](https://github.com/ideasrule/sparta), NASA Exoplanet Archive spectrum | Independent pipeline, no Eureka! controls applicable |
| B23 WASP-80b F322W2 | [Zenodo 8264964](https://zenodo.org/records/8264964) | **Complete Eureka! S1–6 controls and S5 EPF confirmed** |
| W26 WASP-80b F444W | [Pegasus source](https://github.com/TGBeatty/PegasusProject), paper | No published F444W control set verified. The v3 Zenodo placeholder concerns the MIRI reduction |
| HATS-72b, WASP-6b | Public MAST observations | No exact control files located |

The Bell archive is particularly valuable. Its [Zenodo listing](https://zenodo.org/records/8264964) explicitly contains:

```text
S1_WASP80b_transit_F322W2.ecf
S2_WASP80b_transit_F322W2.ecf
S3_WASP80b_transit_F322W2.ecf
S4_WASP80b_transit_F322W2.ecf
S5_WASP80b_transit_F322W2.ecf
S5_WASP80b_transit_F322W2_fitpar.epf
S6_WASP80b_transit_F322W2.ecf
```

The archive specifies Eureka! 0.9, `jwst` 1.8.3 and context 1019. I verified the files' names and existence. The web tool did not return the individual ECF contents.

The [Carter archive file listing](https://zenodo.org/records/10161743/preview/ERS_DataSynthesis_Zenodo.zip?include_deleted=0) includes:

```text
3_SPECTROSCOPIC_LIGHT_CURVES/
    NIRCam_F322W2/R100/S4_wasp39b.ecf
    NIRSpec_PRISM/bins_scale1/S4_wasp39b.ecf
4_TRANSMISSION_SPECTRA/
    Fixed_LimbDarkening/NIRCam_F322W2/R100.csv
    Fixed_LimbDarkening/NIRSpec_PRISM/bins_scale1.csv
    Fixed_LimbDarkening/NIRSpec_PRISM/bins_scale1+dilution.csv
```

### Eureka! repository and ERS demonstrations

I checked the [public demos](https://github.com/kevin218/Eureka/tree/main/demos/JWST), the [quickstart documentation](https://eurekadocs.readthedocs.io/en/v1.4/quickstart.html), and the actual local release at:

```text
/home/imalsky/tmp/eureka_src/Eureka-1.4/
```

Useful templates are `S1_nirx_template.ecf`, `S2_nirspec_fs_template.ecf`, `S2_nircam_wfss_template.ecf`, their corresponding S3 templates, and the common S4/S5 templates.

The ERS quickstart uses a **simulated WASP-39b data challenge**. Its settings are unsuitable as evidence of how the actual ERS observations were reduced.

---

# 2. PRISM reduction practice

## 2.1 WASP-39b, original ERS reductions

R23 acquired 21,500 integrations, each containing five groups. This is the most useful same-observation publication for constructing an actual PRISM Eureka! extraction.

### Four independent reductions

| Step | FIREFLy, adopted spectrum | Eureka! + ExoTEP | tshirt | Tiberius |
|---|---|---|---|---|
| Detector calibration | Modified `jwst` 1.6.2 | Eureka! wrapper around `jwst` 1.6.0 | Modified `jwst` 1.6.0, pmap 0930 | FIREFLy-processed detector data |
| Bias | Custom early calibration | Custom bias | Custom instrument-team bias | Inherited |
| Jump | Skipped | Skipped | Skipped | Inherited |
| Dark | Skipped | Default steps except stated modifications | Skipped | Inherited |
| Saturation | Entire column flagged at affected group | ~85% full well, group-specific column mask | 90% full well, column mask | Inherited |
| 1/f | Group-level destriping, six edge rows used as reference | ROEBA and group-level subtraction using six rows at each edge, 3σ | Odd/even correction, then column medians, source mask expanded by eight pixels | Initial correction plus residual background |
| Wavelength | Pipeline solution with edge extrapolation | Pipeline calibration | WCS | tshirt WCS evaluated at row 16 |
| Extraction | Width optimized per wavelength using first 350 integrations | Optimal, median profile, half-width 4 | Covariance-weighted, full width 14, centered on row 16 | 10× spatial interpolation, full-width 4 box |
| Additional background | Removed through destriping | Additional S3 subtraction unspecified | Linear per column, outer rows | Linear per column, 3σ, seven edge pixels per side |
| Pixel rejection | Bad/hot pixels, cosmic rays, 5σ cleaning | DQ mask and two 10σ time-clipping iterations | DQ and 50σ profile outliers | Bad-pixel interpolation and 10, 9, 8σ iterations |
| Spectral bins | 207 variable bins, 3.3–60 nm | One column per fit, four-point binning for display | 116 four-column bins | 440 single-column or 147 three-column bins |
| Initial trim | 3,000 integrations | None in Table 2 | Table 2 indicates trimming | 2,000 integrations |
| HGA | Integrations 20750–20758 | No explicit interval given | 23:20:01–23:21:08 UTC, 2022-07-10 | Integrations 20751–20765 |
| Systematics | Baseline and measured position shifts | Linear time trend and fitted scatter | Exponential and quadratic time baseline | Quadratic time plus linear x and y |
| Limb darkening | Adjusted theoretical quadratic combination, one combination free | Both quadratic coefficients free | Quadratic free | \(u_1\) free, \(u_2\) fixed from 3D models |

Source: [R23, Methods, Data Reduction and individual pipeline subsections](https://arxiv.org/abs/2211.10487).

The most relevant explicit instructions are:

> “We skip the jump detection step”

and

> “We perform the optimal extraction over 8 rows centered on the source position”

The latter is described by the authors as a half-width of four pixels. The current Eureka! release implements a nine-row integer aperture for that setting, as discussed below.

The Eureka! reduction also:

- Cropped columns 14–495.
- Located the trace with a Gaussian fit to the spatial profile.
- Skipped photometric calibration and `extract_1d`.
- Used ExoTEP for remaining clipping and light-curve fitting.
- Applied a 20-point running median and 3σ rejection to flux and position diagnostics.
- Fixed white-light geometry for spectroscopic fits.

Thus the ERS PRISM result often referred to as “Eureka!” was not fitted end-to-end with Eureka!.

## 2.2 Saturation — the principal PRISM issue

There are three distinct published strategies.

### A. Recover the saturated region using fewer groups

R23 extended the group flags across the entire affected column. If saturation starts at group \(g\), only groups preceding \(g\) are used.

For the five-group WASP-39b observation:

| First saturated group | Usable groups |
|---|---:|
| None | 5 |
| 5 | 4 |
| 4 | 3 |
| 3 | 2 |
| 2 | 1 |
| 1 | 0 |

In particular, the original analysis attempted recovery using a single group in the brightest region. That was a deliberate historical choice with substantial subsequent qualification.

R23's Eureka! team inspected the uncalibrated group medians and manually supplied the affected column ranges. The paper does not give a complete machine-readable list of those ranges.

### B. Exclude the affected region

**This is my recommended approach for WASP-39b.**

C24's Methods, *NIRSpec PRISM Saturation*, places the partially saturated region at approximately **0.63–2.06 μm**. It describes a more conservative 70–75% threshold, discusses first-group effects and imperfect linearity, and evaluates a detector dilution correction.

Its conclusion includes:

> “Our recommendations are to avoid partial saturation of NIRSpec PRISM”

[C24, Methods, NIRSpec PRISM Saturation](https://arxiv.org/abs/2407.13893).

C24 constructed its white curve from 2.0–5.5 μm and excluded saturated PRISM measurements from atmospheric modeling. E24 subsequently used the same observation and explicitly selected:

> “only the unsaturated 2.0-5.0 μm region of the spectrum”

[E24, Methods, Data analysis](https://arxiv.org/html/2407.10294v1).

**My science recommendation is 2.06–5.348 μm before the survey's overlap cuts**, dropping any bin whose lower edge falls below 2.06 μm. The precise combination of endpoints is my conservative implementation of C24, so it is classified as NO-PRECEDENT below.

Using 2.0–5.0 μm verbatim would have an even more direct published precedent.

The survey already retains NIRISS and other WASP-39b observations. There is little scientific incentive to reconstruct the saturated blue PRISM water bands for the retrieval.

### C. Fix the number of usable groups per pixel across the visit

S24, §4.1.1, develops an alternative to whole-column masking.

- Defines persistent saturation by at least 10% of integrations having a saturated group.
- Finds that region at approximately 0.69–1.91 μm.
- Uses `n_pix_grow_sat=3`.
- Combines group DQ information across all segments.
- If the minimum available group count is at least two, fixes that count for the pixel throughout the visit.
- If one-group integrations comprise at least 10% of its timeline, uses one group throughout.
- Otherwise rejects the rare one-group integrations and imposes two groups on the remainder.

The motivation is that changing between one- and two-group fits during a visit creates artificial time-series variability. S24 still cautions against interpreting the recovered saturated spectrum.

This is a valuable diagnostic alternative. It is not an ECF-only implementation.

### What to do for the other four PRISM visits

**Kepler-12b:** K26 §2 explicitly says:

> “the observations remain below the detector saturation limit for all wavelengths.”

Use the five groups, subject to ordinary DQ rejection.

**HATS-72b and WASP-6b:** the actual affected columns must be measured from each visit. Do not copy WASP-39b's wavelength exclusion or column numbers to them.

T26 Appendix A.1 gives an unusually useful quantitative precedent:

> “a conservative threshold of 70% the well depth (45875 ADU).”

I would construct a visit-wide raw-count diagnostic for every group, using the brightest trace pixel of each column and the median across integrations. Identify:

1. Columns above the conservative well-depth threshold.
2. Columns with persistent group saturation in DQ.
3. Columns that change usable group count during transit.
4. The usable wavelength intervals for the full group count.

Use all available groups in clean columns. For affected regions I recommend excluding the affected columns from science, rather than recovering one-group slopes.

The exact threshold-to-mask decision for the latter two planets remains a survey choice.

## 2.3 Background subtraction, 1/f and jump detection

The SUB512 subarray has 32 rows and no physical reference pixels. S24 §4.1 states:

> “The SUB512 subarray used in the Prism observation has no reference pixels available”

[S24, §4.1](https://arxiv.org/html/2405.06737v1).

The useful operational consensus is:

- Correct correlated noise **before slope fitting**, independently per group.
- Exploit the nearly horizontal trace.
- Use unilluminated rows above and below the spectrum.
- Remove outliers before estimating the background.
- Optionally perform a second residual subtraction at Stage 3.

The numerical choices vary.

| Paper | Stage 1 background | Extra odd/even correction | Stage 3 |
|---|---|---|---|
| R23 Eureka! | Six rows each edge, median, 3σ | Six rows | Optimal ±4 |
| S24 JexoPipe | Five rows each edge, clipped mean | No custom ROEBA | Box baseline, optimal tested |
| K26 JExoRES | Column-by-column, group level | Unspecified | Optimal, time-varying PSF |
| G26 Eureka1 | Seven rows each edge, median, 3σ | Eight rows | Median background beyond ±9, optimal ±3 |
| G26 Eureka2 | Eight rows each edge | As above | Background beyond ±7, optimal ±4 |
| T26 Eureka! | Seven rows each edge, median | Seven rows | Background beyond ±7, optimal ±3 |
| L26 ExoTiC-JEDI | Per-group unmasked column median | Custom bias correction | Extraction details incomplete |

The jump step is frequently skipped for three- to five-group PRISM ramps. R23, S24 and T26 all support this. L26 instead used a threshold of 15.

**Recommendation:** `skip_jump True`. Use the downstream temporal and profile rejection steps to handle cosmic rays. A threshold-15 alternative is appropriate for a sensitivity test.

## 2.4 Kepler-12b — the critical departure from the survey model

K26 is particularly relevant because it describes the exact two visits and was available in the workspace.

Each visit contains 29,131 integrations with five groups, spanning about 11 hours.

| Stage | K26 method |
|---|---|
| 1–2 | JExoRES using the JWST pipeline, extra column-by-column group-level background subtraction |
| 3 | Horne optimal extraction, iterative 5σ rejection, first three principal components as time-varying PSF |
| Channel quality | Mask a channel in an integration when rejected pixels contain over 20% of its flux |
| Temporal cleaning | 4σ clipping after median high-pass filtering |
| HGA | Mask ten integrations following the HGA movement in visit 1, approximately phase 0.01 |
| Initial trim | First 15 minutes of both visits |
| Temporal binning | Ten integrations, approximately 14 s, tested against unbinned data |
| White fit | Joint 0.6–5.4 μm fit, batman/catwoman, GP, MultiNest |
| Spectral resolution | Two detector pixels per bin |
| LD | Empirically calibrated MPS-ATLAS quadratic law |
| Spectroscopic fitting | Separate visits, transit depths, exponential amplitude, white-noise inflation, common parameters fixed |
| Covariance | Explicit propagation of correlated uncertainties |

K26 §2.1:

> “We also removed the first 15 minutes of each visit to exclude any short-lived settling behaviours.”

The more important finding is §2.2:

> “The data strongly favour an exponential settling trend over a linear trend”

The paper reports **\(\ln B=13.2\)**. The independently fitted timescales are approximately 5.6 and 6.1 hours. Appendix D finds stronger exponential trends at short wavelengths, with a flux-dependent timescale.

This is evidence that trimming 15 minutes alone is insufficient to reproduce the paper's baseline model.

**I would retain the mandated linear baseline for the survey reduction, but make the K26 exponential comparison a required diagnostic before accepting either visit.** A fitted white-noise multiplier cannot remove a coherent time-dependent bias.

K26 also finds significant empirical limb-darkening offsets of approximately \(+0.046\) and \(-0.093\) in the two quadratic coefficients relative to its stellar-model calculation. That is another plausible source of disagreement with the survey's fixed Stagger fits.

## 2.5 Wavelength calibration and flat field

The early PRISM reductions faced several calibration issues that should be separated.

- R23 encountered an incomplete early superbias reference and used a custom bias frame.
- FIREFLy extrapolated the wavelength calibration at detector edges, checking that offsets were below half a pixel.
- Tiberius used the JWST WCS evaluated at detector row 16.
- S24 used the two-dimensional WCS and wavelength correction, then performed box extraction on wavelength bins. It also tested optimal extraction.
- S24 §4.2.3 omitted flat-field calibration because the references were incomplete.
- T26 Appendix A.3 skipped `flat_field` because it could remove part of the spectral trace. G26 §3.2 also skipped flat-field and photometric calibration.

S24 states:

> “we have not applied a flat field step as the reference files were not complete”

[S24, §4.2.3](https://arxiv.org/html/2405.06737v1).

The 2022 calibration state should not automatically be assumed to persist in `jwst` 2.0.1 and pmap 1535.

My recommendation is to retain the existing survey's skipped PRISM flat and photom steps. Use the valid WCS of the current pipeline, check it against identifiable stellar absorption features and published wavelength grids, and avoid extrapolating detector edges.

I found **no checked source establishing a universal numerical PRISM wavelength shift that should be applied to these five observations**.

## 2.6 Binning and systematic slopes

A vital distinction is that **one detector column is not necessarily one native spectral resolution element**.

C24's *Wavelength Binning Scheme for Spectrophotometric Light Curve Extraction* uses Pandeia's dispersion and resolving-power curves. At wavelength \(\lambda\), with dispersion \(D\) in μm per pixel and instrument resolving power \(R_{\rm inst}\), the approximate number of detector columns per resolution element is

\[
N_{\rm pix}=\left\lceil\frac{\lambda}{D R_{\rm inst}}\right\rceil.
\]

They accumulate complete columns, increase the required count if the resolution varies within the bin, and merge an incomplete final bin into the preceding one.

Their recommended extraction has 147 native-resolution PRISM measurements. The original ERS Eureka! extraction instead fitted individual columns. K26 used two-column resolution elements.

For this survey, use the C24 definition of native spectral resolution wherever \(R_{\rm inst}<100\). Elsewhere, use R100. Fit the binned time series directly.

### Pre-transit slopes

L26 is important because it includes both WASP-39b and WASP-6b.

| Target | PRISM visit-long slope |
|---|---:|
| WASP-39b | −130 ppm/hr |
| WASP-6b | −143 ppm/hr |

Source: [L26, Table 1 and §§3.1.2, 3.2.2](https://arxiv.org/pdf/2610.32746).

The strongest chromatic effects occur near **1.6 μm and 3.2 μm**. The latter matters directly to the survey's atmospheric inference.

The report found steeper pre-transit slopes across its G395H NRS1 sample. For PRISM it did **not** establish the corresponding general broadband correlation with magnitude or group count.

For PRISM I would record the pre-transit and post-transit slopes separately, including their wavelength dependence. A consistent slope difference is evidence against a purely linear full-visit model.

---

# 3. NIRCam long-wave grism practice

## 3.1 Detector and observing configurations

All seven grism visits use module A's long-wave detector, **NRCALONG**, also called NRCA5, with GRISMR. Separate simultaneous short-wave images must not enter the spectroscopic extraction.

| Planet | Filter | Subarray | Groups | Integrations | Source |
|---|---|---|---:|---:|---|
| WASP-39b | F322W2 | SUBGRISM256 | 12 | 366 | A23 Methods |
| HD 189733b | F322W2 | SUBGRISM64 | 3 | 10,437 | F24, Z25 Table 1 |
| HD 189733b | F444W | SUBGRISM64 | 4 | 7,877 | F24, Z25 Table 1 |
| HD 209458b | F322W2 | SUBGRISM64 | 4 | 9,473 | X24 §2 |
| HD 209458b | F444W | SUBGRISM64 | 6 | 7,107 | X24 §2 |
| WASP-80b | F322W2 | SUBGRISM256 | 6 | 1,227 | B23, W26 §3.1 |
| WASP-80b | F444W | SUBGRISM256 | 12 | 639 | W26 §3.1, [program 1185](https://www.stsci.edu/jwst/phase2-public/1185.pdf) |

There is a discrepancy in the HD 209458b readout descriptions. X24 describes both as BRIGHT2, while the STScI observation listing identifies BRIGHT1 for observation 3. Use the delivered FITS metadata.

The observation-number order is also different from the chronological/filter order used in the X24 text. Apply their trimming by **filter and integration count**.

## 3.2 WASP-39b F322W2

[A23, Methods, Long-Wavelength Reduction](https://arxiv.org/pdf/2211.10489) is the strongest direct Eureka! recipe for this mode.

### Eureka!, adopted spectrum

| Stage | Published choice |
|---|---|
| 1 | Standard JWST steps, jump threshold 6σ |
| 1/f | No additional correction in the adopted LW reduction |
| 2 | Standard pipeline processing described, common custom wavelength solution |
| 3 crop | Cross-dispersion pixels 4–64, dispersion pixels 4–1704 |
| Trace | Gaussian, integer-pixel straightening |
| Background | Linear column-by-column, exclude ±14 pixels |
| Background clipping | Two iterations at 7σ in time, 7σ during polynomial fitting |
| Extraction | Optimal, median-frame profile, ±9 pixels, 10σ extraction rejection |
| 4 | 15 nm spectral bins, roughly 15 pixels, 2.420–4.025 μm |
| 5 | emcee, linear trend in time, quadratic LD with fitted coefficients |
| Trimming | No large initial LW ramp reported |

Two key excerpts:

> “We did not correct for 1/𝑓 noise in the final LW reduction”

> “We found a linear model in time was sufficient to detrend the data”

[A23, main text around Fig. 1](https://arxiv.org/pdf/2211.10489).

HANSOLO started from `rateints`, applied LACOSMIC, fitted Moffat profiles, subtracted a linear background outside ±20 pixels, extracted a ±3-pixel box, cross-correlated spectra and replaced normalized 3σ outliers.

tshirt performed ROEBA using columns 1847–2044, then covariance-weighted extraction centered at row 34 with ±5 pixels, 3σ-clipped linear backgrounds and a spline spatial profile.

The fourth analysis, chromatic-fitting, used the Eureka! extraction with an independent light-curve model.

C24 reused the A23 Eureka! stellar spectra, performed a joint white analysis with a time GP for NIRCam, then a first-order temporal polynomial with fixed quadratic limb darkening for the individual spectral channels.

**C24's R100 spectrum is therefore a very close comparison target for this survey.**

## 3.3 HD 209458b — two published Eureka! recipes

### Xue et al. 2024

[X24 §2](https://arxiv.org/html/2310.03245v2):

> “we did a group-level background subtraction and we increased the jump detection threshold to 6.0.”

| Stage | X24 Eureka! |
|---|---|
| 1 | Group-level background subtraction, jump threshold 6 |
| 2 | Otherwise standard pipeline |
| 3 | Linear column background outside ±13 pixels, integer trace straightening |
| Extraction | Optimal ±8 pixels, median frame cleaned at 10σ |
| 4 | 0.04 μm nominal channels, full-band white curves, 9σ rejection |
| Early trim | F444W first 990 integrations, F322W2 first 1,176 |
| 5 | batman, linear trend, dynamic nested sampling |
| Geometry | Determined primarily from the less noisy F322W2 white curve, visit-specific midpoint |
| LD | Fitted quadratic Kipping parameters after testing theoretical 3D coefficients |
| Additional rejection | Five spectroscopic curves with fitted scatter greater than 1.6× photon noise excluded |

SPARTA independently fitted the ramps and used spatial centers 35 and 33 for F322W2 and F444W respectively, an eight-pixel extraction window and dynamic nested sampling.

The approximately one-hour trim is an especially useful precedent for the survey because it permits a linear baseline.

### Maguire et al. 2026

[M26 §§II.1.1–II.1.2](https://arxiv.org/html/2609.16834v1) re-reduced the same data with Eureka! 1.2.1 and Tiberius.

Eureka! used:

- CRDS 1364.
- Jump threshold 10.
- `photom` skipped.
- No additional group-level background in the fiducial run.
- Integer curvature correction.
- Weighted column background outside ±8 pixels.
- Optimal extraction with half-width 3.
- F322W2, 50 or 25 bins over 2.405–4.051 μm.
- F444W, 40 or 20 bins over 3.857–5.056 μm.

They also directly tested group-level row correction and concluded:

> “including this row-by-row subtraction does not significantly improve the residuals”

[M26 §II.1.1 and Fig. A1](https://arxiv.org/html/2609.16834v1).

Their Tiberius reduction used `jwst` 1.8.2 and pmap 1464, replaced temporal 5σ outliers and DQ-flagged pixels, traced using Gaussian fits and a fourth-degree polynomial, subtracted a column median excluding 48 central pixels, and summed an eight-pixel-wide aperture.

M26 used a joint orbital fit including external data and SW photometry, fixed nonlinear Stagger limb darkening, linear spectroscopic baselines, error inflation and Harmonica/catwoman limb fits.

For this survey, I prefer X24's extraction widths and early trimming, alongside M26's explicit precedent for omitting extra group-level correction.

## 3.4 HD 189733b

[F24, Methods, Data analysis](https://arxiv.org/abs/2407.06163) describes four complete independent analyses. Its preferential atmospheric spectrum came from Analysis A.

| Step | A, Fu | B, Deming | C, SPARTA | D, Eureka! |
|---|---|---|---|---|
| Detector | Standard `jwst`, jump off | Same starting rates | Independent ramps, bias, refpix, linearity and dark | Standard S1–2, jump off |
| 1/f/background | Per-row unilluminated medians | Same | Row median, then edge-row column median | Row subtraction plus linear column background |
| Trace | Cross-correlation and cubic polynomial | Gaussian, smoothed across nine columns | Gaussian and quadratic polynomial | Brightest spatial pixel |
| Extraction | Six-pixel-wide aperture | Central ±5 pixels | ±6 fractional-pixel box | **Optimal ±7** |
| Rejection | >5σ baseline outliers | >3.5σ after fit | >4σ LC | DQ and 10σ pixel time rejection |
| Background exclusion | Unilluminated columns | Unilluminated columns | Rows 4–11 and 57–64 for column estimate | **±11 pixels** |
| Early trim | No fixed trim identified | No fixed trim identified | 30 minutes | **100 integrations** |
| Baseline | Linear, exponential, amplifier residual correction | Quadratic phase and exponential | Exponential, time and x/y | Exponential, linear time and quadratic y |
| Spot | Mask white, model spectral | Model feature | Mask all fits | Mask integrations |
| LD | Fixed first quadratic coefficient | First fixed | Second free | First fixed, second free |

Analysis D gives particularly useful statements:

> “We omitted the jump step”

> “We drop the first 100 integrations because of the strong ramp”

[F24, Methods, Analysis D](https://arxiv.org/abs/2407.06163).

Its detector windows were 4–1704 for F322W2 and 780–2000 for F444W, and its spectral bins were 15 nm.

**The substantial caveat:** all four analyses included some nonlinear time dependence. The wavelength-dependent ramp in F322W2 is largest around 3 μm.

### Zhang et al. 2025 update

[Z25 §§2–3](https://arxiv.org/pdf/2410.22398) provides an independent SPARTA reanalysis.

- Custom two-pass ramp fitting, subtracting the median group residuals and subsequently rejecting >14σ outliers.
- Row-wise medians using columns 1894–2044 for F322W2 and 4–600 for F444W.
- Column background from the detector edge rows.
- Median-frame trace template and optimal extraction with half-width 5, iterative 5σ rejection.
- 50 nm spectral bins.
- Exponential ramp and linear terms in x, y and time.
- Geometry averaged between the white fits.
- Spectroscopic \(u_1\) fixed from the 3D Stagger grid, \(u_2\) free.
- No unocculted-spot or nightside correction.
- Exclusion of the F322W2 3.95–4.00 μm edge bin.

This is the correct primary comparison spectrum for the maintainer's no-correction policy.

## 3.5 WASP-80b

### Bell et al. 2023, F322W2

[B23, Methods](https://arxiv.org/abs/2309.04042) provides the following Eureka! settings:

| Stage | Published choice |
|---|---|
| 1 | Jump threshold 6σ, otherwise standard steps, no extra GLBS in fiducial Eureka! analysis |
| 2 | Skip `photom` |
| 3 | x 15–1709, y 5–64, DQ mask, 5σ temporal background rejection |
| Extraction | Optimal extraction, median frame smoothed spectrally by 13 pixels |
| Spatial tracking | Gaussian position and PSF width for decorrelation |
| 4 | 113 channels, nominal 0.0146 μm, 2.420–4.025 μm |
| Outliers | >10σ against a 50-integration high-pass filter |
| 5 | Starry, linear time + spatial position and width, white-noise multiplier |
| LD | Fitted quadratic |
| Sampling | PyMC3 NUTS, orbital parameters fixed to broadband median for spectroscopic fits |

The first 110 integrations were removed from the **eclipse**. That is not a transit trimming instruction.

The tshirt comparison used ROEBA, a 6σ jump threshold, an imaging flat `jwst_nircam_flat_0266.fits`, column background subtraction and a covariance-weighted rectangular extraction. It used a quadratic time baseline and 300 time bins.

Bell explicitly found:

> “There is no evidence for stellar activity in either observation nor any starspot crossings in the transit observations”

[B23, Methods, Lightcurve Fitting](https://arxiv.org/abs/2309.04042).

### Triantafillides et al. 2026, both filters

[W26 §§3.1–3.7](https://arxiv.org/html/2604.13168v3) resolves the missing F444W precedent.

| Stage | Pegasus, adopted | Eureka! | tshirt |
|---|---|---|---|
| Starting data | `uncal` to `rateints`, pmap 1303/1210 | B23 S3 products for F322W2, standard detector calibration for F444W | `jwst` 1.13.4, pmap 1230 |
| Jump | Standard processing described | 6σ | 6σ |
| 1/f and background | Per-amplifier second-order 2D spline, 3σ rejection | Linear per-column background outside 14/15 pixels | ROEBA instead of refpix, skip dark, subsequent column background |
| Extraction | Optimal, median spatial profile, fractional edge treatment | Median-profile optimal, half-widths **9/5** | Covariance weighting, half-width 5 |
| Bins | 0.015 μm | 0.015 μm | 0.015 μm |
| Outliers | 4σ | 4σ, 20 integrations, manual noisy-column masking | 5σ from model |
| F444W trimming | Not specified numerically | **First and last 75 integrations** | Not specified |
| Systematics | Linear time | Linear time, position, PSF width, error inflation | Linear time and focal-plane housing temperature |
| Sampling | batman and emcee | batman or fleck and dynesty | Independent fitting |
| LD | Polynomial-adjusted MPS2 | Same adjusted MPS2 | Empirically scaled model |

W26 §3.2.2:

> “we also trimmed the first 75 and last 75 integrations”

The Pegasus reduction masks target rows 12–52 for F322W2 and 5–70 for F444W, and masks a nearby background star at rows 200–220 and 180–200, respectively. This matters if using the full SUBGRISM256 frame for background estimation.

The W26 Eureka! analysis gives the exact missing aperture and background widths for each of these filters.

## 3.6 NIRCam 1/f noise

NIRCam's fast read direction is approximately along the dispersed spectrum, across four amplifiers. This makes the PRISM column-subtraction procedure inappropriate as a direct substitute for NIRCam 1/f treatment.

Three published approaches are defensible.

| Approach | Precedent | Assessment |
|---|---|---|
| No additional 1/f step, retain normal detector processing and column background | A23, B23 Eureka!, M26 | Well-supported starting point |
| Group-level ROEBA using unilluminated columns | A23 tshirt, B23 tshirt, W26 tshirt | Useful independent test, potential absolute depth changes |
| Row background from unilluminated columns after ramp fitting | F24, Z25 | Strong direct precedent for HD 189733b |
| Full-frame per-amplifier 2D background | W26 Pegasus | Particularly attractive for SUBGRISM256 |

For SUBGRISM64, there is little vertical sky. Unilluminated columns exist mainly in one amplifier, and using their signal to correct the whole row cannot remove all amplifier-dependent correlated noise.

For SUBGRISM256 there is more sky, which permits full-frame modeling and masking contaminating sources. However, the default `jwst` 2.0.1 NIRCam grism `extract_2d` produces a **64-row cutout**. A full-frame correction must occur before that cutout, or the extraction height must be explicitly changed.

B23 provides an important warning. Its otherwise independent Eureka! and tshirt spectra differed by 161 ppm in absolute depth. Turning off tshirt's ROEBA led to a 157 ppm change, bringing the reductions into agreement.

I would not impose ROEBA on every observation.

## 3.7 NIRCam wavelength calibration and flat field

A23 derived a third-degree polynomial from commissioning program 1076. The original CRDS linear approximation was inaccurate toward the blue end by up to approximately 50 nm. Their calibrated stellar lines agreed to within 1 nm.

Z25 §3 independently identifies another problem:

> “off by ∼30 nm in some regions of both the F322W2 and F444W bandpasses”

[Z25 §3, wavelength calibration discussion](https://arxiv.org/pdf/2410.22398).

They report a September 2023 STScI calibration update.

This matters at R100. A 30 nm error is a whole resolution element near 3 μm.

Eureka! 1.4's `poly_wavelength=True` selects built-in Schlawin solutions. Inspection of `S3_data_reduction/nircam.py` shows:

- F322W2 uses a cubic polynomial.
- F444W uses a linear relation.
- `poly_wavelength=False` uses the pipeline `WAVELENGTH` extension.
- `wave_pixel_offset` is an optional displacement of the built-in solution.

I recommend the template's built-in solution as the starting point, with a mandatory comparison against the current CRDS WCS and observed stellar features. Any empirical offset requires documentation.

For the flat field, retain `skip_flat_field=False` on NIRCam. This is the actual NIRCam demo default and is consistent with standard S2 processing in the Eureka! literature. B23's separate imaging-flat procedure belongs specifically to tshirt.

## 3.8 Occulted starspots

### HD 189733b F322W2

There are three published definitions.

| Source | Window | Treatment |
|---|---|---|
| F24 Analysis A/B | Phase −0.0005947 to +0.0068871 | A masks white fit and models the feature in spectroscopic fits |
| F24 Analysis C and Z25 §3 | **Phase −0.000519 to +0.00695** | Mask during fitting |
| F24 Analysis D, Eureka! | Integrations **6500–7200** | Mask in F322W2 |

Z25's exact sentence is:

> “For the F322W2 transit, we mask the starspot crossing (defined as phases -0.000519 to +0.00695).”

[Z25 §3](https://arxiv.org/pdf/2410.22398).

For a period of approximately 2.219 days, the corresponding interval is

\[
T_0-1.66\ {\rm min} \quad\text{to}\quad T_0+22.21\ {\rm min}.
\]

**Recommendation:** adopt the Z25 phase window in both white and spectroscopic fits. Compute it from the visit's mid-transit time, check its location against the white residuals, and translate it to the original integration indices.

Check the integration-number convention when comparing against F24's 6500–7200. Those numbers must not silently refer to an already trimmed series.

There is no corresponding published crossing in HD 189733b F444W.

### WASP-80b

The visits must be treated differently.

- F322W2: B23 explicitly found no crossing.
- F444W: W26 reports activity just before egress.

W26 §3.5 says:

> “In the broadband joint transit model, we mask the occulted starspots in these lightcurves.”

For the wavelength-dependent modeling they instead used:

- **Pegasus:** a Gaussian crossing with center and width constrained by simultaneous F210M photometry, and wavelength-dependent amplitude fitted.
- **Eureka!:** three occulted spots modeled with fleck, using the simultaneous F210M data to constrain the morphology.

The latter found approximate spot longitudes of 18.3°, 38.5° and 60.1° east of the sub-observer point.

**I found no numerical published integration or phase mask for the WASP-80b F444W crossing.** Those longitudes cannot safely be converted into an integration mask without the complete fitted geometry and spot sizes.

The project's `todo.md` explicitly calls for masking occulted spots in WASP-80b. I would use the simultaneous F210M white curve solely to establish the crossing interval, verify the interval in the LW residuals, and apply that fixed time mask to all F444W fits.

The exact mask derivation and its application to all spectroscopic channels are NO-PRECEDENT choices for this observation.

## 3.9 Is short-wave photometry included?

| Paper | SW use |
|---|---|
| A23 | F210M independently extracted and used |
| C24 | F210M included in joint white analysis |
| X24 | F212N analyzed, excluded from atmospheric retrieval owing to very high scatter |
| F24 | SW analyzed independently, excluded |
| Z25 | SW excluded from analysis |
| M26 | F212N included in joint orbital analysis |
| W26 | F210M used for orbital and spot constraints |

The survey should use **only the LW grism for spectroscopic retrievals**. The special-purpose use of WASP-80b F210M to identify a crossing is consistent with how useful that measurement was in W26.

---

# 4. Proposed Eureka! 1.4 recipes

## 4.1 Classification and implementation conventions

I use the requested three classes.

- **PUBLISHED** — the methodological choice or numerical setting is explicitly stated in the named paper. A precedent from another target is identified.
- **DEFAULT** — the relevant Eureka! 1.4 template or documented code fallback, with no identified reason to change it for that application.
- **NO-PRECEDENT** — the exact survey implementation was not established in the checked literature. This includes mandated survey choices when the papers do something materially different.

The source references in the tables refer to the sections and quotations above. I have separated settings where a single row would otherwise imply misleading provenance.

Some survey operations require external driver logic. I identify them as **driver**, rather than inventing an ECF key.

The actual installed source I checked is:

```text
/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages/
```

I also checked the corresponding release templates under:

```text
/home/imalsky/tmp/eureka_src/Eureka-1.4/demos/JWST/
```

## 4.2 Important translation details from the actual code

These are relevant before interpreting either recipe.

| Issue | Eureka! 1.4 behavior I verified |
|---|---|
| S1 `masktrace=True` | Overrides `bg_y1` and `bg_y2`. Cannot retain the published fixed edge-row prescription by setting the two bounds alone |
| S1 `ignore_low=600` | G395 demo value. Invalid for a 512-column PRISM array if this trace-mask path is used |
| `bg_method=median` | Controls the robust residual statistic during fitting. The background polynomial itself is fitted with `np.polyfit`. A degree-zero fit is a clipped constant, not literally a median |
| S1 edge rows | `background.fitbg` uses indices below `bg_y1` and above `bg_y2`, including neither boundary in the sky selection |
| `refpix_corr=True` | Custom odd/even correction. The code warns that using it simultaneously with GLBS may be redundant, although several published PRISM reductions do both |
| `dq_sat_percentile` | Percentile of group DQ arrays. It does **not** specify percentage of full well |
| `ramp_fit_suppress_one_group` | Defaults to `True`. Historical single-group recovery requires deliberate intervention |
| `spec_hw=h` | Integer aperture spans \(2h+1\) rows |
| `bg_hw=h` | S3 internally sets `bg_y1=center-h`, `bg_y2=center+h+1`. The precise background pixel selection is slightly asymmetric |
| S3 `bg_row_by_row=True` | Current `s3_reduce.py` performs row subtraction before cropping, then sets `bg_row_by_row=False` and `bg_deg=None`. This disables the subsequent ordinary column fit in that processing path and risks different behavior across batches |
| `p5thresh` | Inactive with `fittype=meddata` in the current metadata logic |
| `p7thresh` | Actual iterative optimal-extraction rejection threshold |
| S4 `box_width` | The installed clipping routine uses a convolved boxcar mean followed by median-centered sigma clipping of residuals |
| S5 `manual_clip` | Zero-based, half-open Python slices. Other driver fits will not automatically inherit them |

The S3 row-background behavior is particularly important: **setting `bg_row_by_row=True` alone does not reproduce Fu Analysis D's two-direction correction**.

The relevant source functions are `S1_detector_processing/{s1_meta,group_level,update_saturation,ramp_fitting}.py`, `S3_data_reduction/{background,nircam,nirspec,s3_reduce,s3_meta}.py`, `lib/{clipping,util}.py`, and `S4_generate_lightcurves/{s4_genLC,generate_LD}.py`.

## 4.3 PRISM recipe — Stages 1–3

Use NRS1 only. Begin with the `uncal` exposures and the NIRSpec templates.

### Stage 1

| Stage | ECF setting | Proposed value | Source and evidence | Class |
|---|---|---|---|---|
| 1 | `suffix` | `uncal` | R23 Eureka!, starts with uncalibrated data | PUBLISHED |
| 1 | `skip_saturation` | `False` | R23, S24 §4.1.1, group saturation flags | PUBLISHED |
| 1 | `skip_superbias` | `False` | S24 §4.1, “We used the default superbias files in all cases.” | PUBLISHED |
| 1 | `custom_bias`, `bias_correction` | `False`, `None` | S24 §4.1, default superbias | PUBLISHED |
| 1 | `skip_refpix` | `True` | S24 §4.1, SUB512 has no true reference pixels | PUBLISHED |
| 1 | `refpix_corr` | `True` | R23 Eureka!, G26 §3.2, T26 A.3 | PUBLISHED |
| 1 | `npix_top`, `npix_bot` | `6`, `6` | R23 Eureka!, “using the top and bottom 6 rows” | PUBLISHED |
| 1 | `skip_linearity` | `False` | S24 §4.1 | PUBLISHED |
| 1 | `skip_dark_current` | `False` | S24 §4.1, dark included in baseline | PUBLISHED |
| 1 | `skip_jump` | `True` | R23 Eureka!, T26 A.3, “we skipped the jump step” | PUBLISHED |
| 1 | `skip_clean_flicker_noise` | `True` | Eureka! 1.4 code fallback, GLBS used instead | DEFAULT |
| 1 | `grouplevel_bg` | `True` | R23, K26 §2.1, S24 §4.1 | PUBLISHED |
| 1 | `masktrace` | `False` | Required to implement R23's fixed edge-row selection | PUBLISHED |
| 1 | `bg_y1`, `bg_y2` | `6`, `25` | R23 six rows at each edge, translated to current indexing | PUBLISHED |
| 1 | `bg_deg`, `bg_method`, `p3thresh` | `0`, `median`, `3` | R23 clipped median prescription, approximated by current constant-fit implementation | NO-PRECEDENT N1 |
| 1 | `bg_row_by_row` | `False` | NIRSpec GLBS is column-wise | PUBLISHED |
| 1 | `ignore_low`, `ignore_hi` | `None`, `None` | Inactive for fixed-row mask | DEFAULT |
| 1 | `update_sat_flags` | `False` for science extraction, with separate conservative column exclusion | C24 saturation exclusion, specific implementation below | NO-PRECEDENT N2 |
| 1 | `expand_prev_group` | `False` | Template default | DEFAULT |
| 1 | `ramp_fit_algorithm` | `OLS_C` | Eureka! 1.4 code fallback | DEFAULT |
| 1 | `ramp_fit_suppress_one_group` | `True` | S24 §4.1.1 discusses the default suppression | PUBLISHED |
| 1 | `skip_ramp_fitting`, `skip_gain_scale` | `False`, `False` | Template and standard processing | DEFAULT |
| 1 | `custom_mask`, `custom_linearity` | `False`, `False` | Template, absent a demonstrated reference problem | DEFAULT |
| 1 | `maximum_cores`, `ncpu` | `32`, `6` | Existing survey hardware and template | NO-PRECEDENT N3 |

**Saturation implementation:** standard pipeline saturation rejection remains active. The extra `update_sat_flags` expansion is unnecessary for the science spectrum if the affected columns are removed entirely.

For a separate historical ERS recovery experiment:

```text
update_sat_flags          True
dq_sat_mode               defined
dq_sat_columns            [[a1,b1],[a2,b2],...]
expand_prev_group         False
ramp_fit_suppress_one_group False
```

Each group requires its own `[start,stop)` interval. `defined` currently supports one contiguous interval per group. The values must come from inspection of the actual data.

I would not use this experiment to fill the WASP-39b saturated wavelength gap in the survey.

### Stage 2

| Stage | ECF setting | Value | Source and evidence | Class |
|---|---|---|---|---|
| 2 | `suffix` | `rateints` | Standard Eureka! template | DEFAULT |
| 2 | `skip_extract_2d` | `False` | Pipeline WCS extraction | DEFAULT |
| 2 | `skip_flat_field` | `True` | G26 §3.2, T26 A.3, S24 §4.2.3 | PUBLISHED |
| 2 | `skip_photom` | `True` | R23 Eureka!, “We skip the ‘photom’ step” | PUBLISHED |
| 2 | `skip_extract_1d` | `True` | R23 Eureka!, custom extraction | PUBLISHED |
| 2 | `skip_wavecorr` | `False` | S24 §4.2.3 explicitly includes wavelength correction | PUBLISHED |
| 2 | `slit_y_low`, `slit_y_high` | `-1`, `50` | Eureka! 1.4 NIRSpec fallback | DEFAULT |
| 2 | `waverange_start`, `waverange_end` | `6e-08`, `6e-06` | Eureka! 1.4 NIRSpec fallback | DEFAULT |
| 2 | `skip_bkg_subtract`, `skip_resample`, `skip_pixel_replace` | `True` | Eureka! 1.4 standard calibration settings | DEFAULT |

`skip_wavecorr=False` is a deliberate deviation from the existing G395 template to follow S24. Whether the pipeline actually applies it depends on the product and source classification. Record the step status and compare the resulting wavelength map against the skipped version.

### Stage 3

| Stage | ECF setting | Value | Source and evidence | Class |
|---|---|---|---|---|
| 3 | `suffix` | `calints` | Template | DEFAULT |
| 3 | `xwindow` | `[14,496]` | R23 Eureka!, columns 14 through 495 | PUBLISHED |
| 3 | `ywindow` | `[0,32]` | Full SUB512 retained for sky, as in edge-row reductions | NO-PRECEDENT N4 |
| 3 | `src_pos_type` | `gaussian` | R23 Eureka! | PUBLISHED |
| 3 | `record_ypos` | `True` | Template | DEFAULT |
| 3 | `curvature` | `None` | S24 nearly linear PRISM trace, exact ECF choice inferred | NO-PRECEDENT N5 |
| 3 | `dqmask` | `True` | R23 DQ masking | PUBLISHED |
| 3 | `expand` | `1` | Template | DEFAULT |
| 3 | `ff_outlier`, `bg_thresh` | `True`, `[10,10]` | R23 two 10σ time-clipping iterations | PUBLISHED |
| 3 | `skip_bg`, `bg_deg` | `False`, `0` | G26 §3.2 second column background | PUBLISHED |
| 3 | `bg_hw` | `9` | G26 §3.2, background outside nine pixels | PUBLISHED |
| 3 | `bg_method`, `p3thresh` | `median`, `5` | G26 median prescription, Eureka! clipped-constant approximation | NO-PRECEDENT N1 |
| 3 | `spec_hw` | `4` | R23 Eureka! and G26 Eureka2 | PUBLISHED |
| 3 | `fittype` | `meddata` | R23 median spatial profile | PUBLISHED |
| 3 | `median_thresh` | `10` | G26 §3.2 | PUBLISHED |
| 3 | `window_len` | `13` | NIRSpec template | DEFAULT |
| 3 | `p7thresh` | `10` | G26 §3.2 and T26 A.3 | PUBLISHED |
| 3 | `nfiles`, `indep_batches`, `max_memory` | `1`, `False`, `0.5` | Template | DEFAULT |
| 3 | `calibrated_spectra` | `False` | Relative transit spectroscopy | DEFAULT |

For Kepler-12b, a useful independent test is `p7thresh=5`, following K26's optimal-extraction rejection. Eureka!'s median spatial profile cannot reproduce K26's three-component time-varying PSF exactly.

I would inspect the full-frame 10σ rejection mask against transit phase. The current template warns that full-frame rejection can remove real transit signals. Revert to background-only clipping if the rejection fraction follows transit phase.

---

## 4.4 NIRCam recipe — Stages 1–3

Use the NIRCam spectroscopic `wfss` templates, despite the data being `NRC_TSGRISM`. Select NRCALONG only.

### Stage 1

| Stage | ECF setting | Proposed value | Source and evidence | Class |
|---|---|---|---|---|
| 1 | `suffix` | `uncal` | F24, W26 | PUBLISHED |
| 1 | `skip_saturation`, `skip_superbias`, `skip_refpix`, `skip_linearity`, `skip_dark_current` | `False` | Standard detector calibration in A23, B23, X24 and F24 D | PUBLISHED |
| 1 | `custom_bias`, `bias_correction` | `False`, `None` | Standard calibration, template | DEFAULT |
| 1 | `skip_jump` | `False`, except HD 189733b `True` | A23, X24, B23, W26. F24 D explicitly omitted jump | PUBLISHED |
| 1 | `jump_rejection_threshold` | `6.0` when enabled | A23, X24, B23, W26 §3.2.2 | PUBLISHED |
| 1 | `grouplevel_bg` | `False` | B23, A23 adopted LW analysis, M26 §II.1.1 | PUBLISHED |
| 1 | `masktrace` | `False` | No S1 custom background or bias correction | NO-PRECEDENT N6 |
| 1 | `refpix_corr` | `False` | Template. No extra PRISM-style pseudo-reference step | DEFAULT |
| 1 | `bg_row_by_row` | `False` | M26 fiducial, A23 and B23 | PUBLISHED |
| 1 | `skip_clean_flicker_noise` | `True` | Code default | DEFAULT |
| 1 | `update_sat_flags`, `expand_prev_group` | `False`, `False` | Template | DEFAULT |
| 1 | `ramp_fit_algorithm` | `OLS_C` | Code default | DEFAULT |
| 1 | `ramp_fit_suppress_one_group` | `True` | Code default | DEFAULT |
| 1 | `skip_ramp_fitting`, `skip_gain_scale` | `False`, `False` | Template | DEFAULT |
| 1 | `maximum_cores`, `ncpu` | `32`, `6` | Survey and template | NO-PRECEDENT N3 |

A `jwst` 2.0.1 detail worth recording: its jump step has separate three- and four-group threshold parameters, defaulting to 6σ and 5σ. Eureka!'s usual `jump_rejection_threshold` sets the general threshold only. Do not claim that configuring 6.0 forces every short-ramp detection branch to use exactly 6σ.

### Stage 2

| Stage | ECF setting | Proposed value | Source and evidence | Class |
|---|---|---|---|---|
| 2 | `suffix` | `rateints` | Template | DEFAULT |
| 2 | `skip_flat_field` | `False` | NIRCam template, A23 standard S2, B23 flat-field precedent | PUBLISHED |
| 2 | `skip_photom` | `True` | B23, W26, M26 | PUBLISHED |
| 2 | `skip_extract_1d` | `True` | W26 §3.2.2, custom extraction | PUBLISHED |
| 2 | `skip_extract_2d` | `False` | Standard TSGRISM processing | DEFAULT |
| 2 | `tsgrism_extract_height` | `None` | NIRCam template. Current `jwst` resolves this to 64 rows | DEFAULT |
| 2 | `skip_bkg_subtract`, `skip_resample`, `skip_pixel_replace` | `True` | Eureka! fallbacks | DEFAULT |

### Stage 3 common settings

| Stage | ECF setting | Proposed value | Source and evidence | Class |
|---|---|---|---|---|
| 3 | `suffix` | `calints` | Template | DEFAULT |
| 3 | `src_pos_type` | `gaussian` | A23 and W26 | PUBLISHED |
| 3 | `record_ypos` | `True` | W26 position and width measurement | PUBLISHED |
| 3 | `poly_wavelength` | `True` | A23 commissioning calibration, NIRCam template | PUBLISHED |
| 3 | `wave_pixel_offset` | `None` | Code default | DEFAULT |
| 3 | `dqmask` | `True` | B23, F24 D | PUBLISHED |
| 3 | `curvature` | `correct` | A23, X24, M26 | PUBLISHED |
| 3 | `expand` | `1` | Template | DEFAULT |
| 3 | `skip_bg`, `bg_deg` | `False`, `1` | A23, X24, F24 D, W26 linear column backgrounds | PUBLISHED |
| 3 | `bg_method` | `median` | NIRCam template, residual rejection statistic | DEFAULT |
| 3 | `bg_row_by_row` | `False` | A23, B23 and M26 fiducial practice | PUBLISHED |
| 3 | `fittype` | `meddata` | A23, X24, W26 | PUBLISHED |
| 3 | `median_thresh` | `10` | X24 §2, median cleaned at 10σ | PUBLISHED |
| 3 | `window_len` | `7`, except WASP-80b F322W2 `13` | Template, B23 explicitly gives 13 | DEFAULT / PUBLISHED |
| 3 | `p7thresh` | `10` | A23 optimal extraction | PUBLISHED |
| 3 | `nfiles`, `indep_batches`, `max_memory` | `1`, `False`, `0.5` | Template | DEFAULT |
| 3 | `calibrated_spectra` | `False` | Template | DEFAULT |

### Stage 3 visit-specific settings

This is where the direct same-target literature is most useful.

| Target/filter | `xwindow` | `ywindow` | `spec_hw` | `bg_hw` | `ff_outlier`, `bg_thresh`, `p3thresh` | Source and class |
|---|---|---|---:|---:|---|---|
| WASP-39b F322W2 | `[4,1704]` | `[4,64]` | 9 | 14 | `False`, `[7,7]`, 7 | A23, **PUBLISHED** |
| HD 189733b F322W2 | `[4,1704]` | `[4,64]` | 7 | 11 | `True`, `[10]`, 7 | F24 D, **PUBLISHED** for x, aperture, background and time rejection. y and spatial threshold borrowed from A23 |
| HD 189733b F444W | `[780,2000]` | `[4,64]` | 7 | 11 | `True`, `[10]`, 7 | F24 D, same qualification |
| HD 209458b F322W2 | `[4,1748]` | `[4,64]` | 8 | 13 | `False`, `[7,7]`, 7 | Aperture/background X24, A23 rejection. Crop **NO-PRECEDENT N7** |
| HD 209458b F444W | `[780,2044]` | `[4,64]` | 8 | 13 | `False`, `[7,7]`, 7 | Same, crop **NO-PRECEDENT N7** |
| WASP-80b F322W2 | `[15,1709]` | `[5,64]` | 9 | 14 | `False`, `[5,5]`, 7 | B23 and W26, **PUBLISHED**, with A23 spatial threshold |
| WASP-80b F444W | `[780,2044]` | `[5,64]` | 5 | 15 | `False`, `[5,5]`, 7 | W26 aperture and background, B23/A23 clipping, crop **NO-PRECEDENT N7** |

These are half-open Python windows. Some papers describe inclusive endpoints without giving their Python slices. The one-pixel endpoint interpretation should be recorded as an implementation convention.

For F24 D, use `src_pos_type=max` in the direct reproduction check. My recommended production choice retains Gaussian tracking and curvature correction to match the other visits. That particular combination for HD 189733b is **NO-PRECEDENT N8**.

### HD 189733b additional row correction

The closest published fit to the adopted comparison spectrum warrants a separate correction for this target.

| Stage | Setting | Proposed value | Source | Class |
|---|---|---|---|---|
| Between S2 and S3 crop | Driver operation | Subtract per-row median of valid columns 1894–2044 for F322W2 and 4–600 for F444W | Z25 §3, unilluminated columns | PUBLISHED |
| 3 | `bg_row_by_row` | `False`, subsequently perform ordinary linear column fit | Required to retain both corrections in Eureka! 1.4 | NO-PRECEDENT N9 |

Apply this to the rate/calibrated images before the spectral x crop, honoring DQ and excluding reference pixels.

The two-step implementation is an integration of Z25's row correction with F24 D's optimal extraction. A strict stock-ECF-only run would omit the extra row correction and should be distinguished as a different reduction.

---

# 5. Common Stages 4–5 and visit-specific overrides

## 5.1 Stage 4 wavelength grids

For constant R100, the survey's existing edge ratio is correct:

\[
\frac{\lambda_{i+1}}{\lambda_i}
=\frac{2R+1}{2R-1}
=\frac{201}{199}.
\]

For PRISM, define instead

\[
R_{\rm target}(\lambda)=\min\left(100,R_{\rm inst}(\lambda)\right).
\]

Use C24's complete-column method in the native-resolution regime. Generate `wave_input` explicitly. No ordinary scalar `nspecchan` setting represents this hybrid grid.

| Target/filter | Recommended initial wavelength domain, μm | Evidence |
|---|---:|---|
| WASP-39b PRISM | **2.06–5.348** | C24 native red edge and saturation boundary, N10 |
| Kepler-12b PRISM | 0.6–5.4 | K26 §2 |
| HATS-72b PRISM | 0.6–5.3, valid unsaturated intervals only | G26, T26, L26 precedent, N10 |
| WASP-6b PRISM | 0.6–5.3, valid unsaturated intervals only | L26, N10 |
| WASP-39b F322W2 | 2.420–4.025 | A23, C24 |
| HD 189733b F322W2 | 2.40–3.95 | Z25 |
| HD 189733b F444W | 3.90–5.00 | Z25 |
| HD 209458b F322W2 | 2.405–4.051 | M26 |
| HD 209458b F444W | 3.857–5.056 | M26 |
| WASP-80b F322W2 | 2.45–3.95 | W26 §3.2.1 |
| WASP-80b F444W | 3.89–5.06 | W26 §3.2.1 |

These domains precede the survey's 1.02 μm retrieval minimum and instrument-overlap selection.

The operational choice of anchoring R100 at the stated blue endpoint and keeping only complete terminal R100 bins follows the G395M driver. It is **NO-PRECEDENT N11** as a common recipe across these visits.

Check especially the red channels of F444W. Eureka! 1.4's ExoTiC-LD integration can extrapolate its throughput to 5.045 μm. The proposed published domains extend slightly past that location. Verify the effective LD weighting before accepting any terminal bin beyond the throughput support.

## 5.2 Stage 4 settings

| Stage | ECF setting | Value | Source and evidence | Class |
|---|---|---|---|---|
| 4 | `wave_input` | Two-column, wavelength-low/high file | C24 native spectral construction, H26 R100 | PUBLISHED |
| 4 | `nspecchan` | `None`, supplied via `wave_input` | Existing driver convention | NO-PRECEDENT N11 |
| 4 | `compute_white` | `True` | All primary reductions | PUBLISHED |
| 4 | `wave_min`, `wave_max` | Appropriate white band, excluding saturation and invalid edges | C24, K26, A23, W26 | PUBLISHED / N10 |
| 4 | `mask_columns` | Known bad and deliberately excluded detector columns | W26 §3.2.2 manually masks noisy wavelength elements | PUBLISHED |
| 4 | `mad_sigma`, `mad_box_width` | `15`, `20` | H26 §3.1.1, approximated by the existing survey implementation | NO-PRECEDENT N12 |
| 4 | `clip_unbinned` | `False` | Template | DEFAULT |
| 4 | `clip_binned` | `True` | H26, W26 | PUBLISHED |
| 4 | `sigma`, `box_width` | `5`, `25` unless overridden below | H26 §3.1.1, “outliers >5σ on the rolling median (25 pixels)” | PUBLISHED |
| 4 | `maxiters` | `5` | G26 §3.2, T26 A.4 | PUBLISHED |
| 4 | `boundary`, `fill_value` | `fill`, `mask` | Template | DEFAULT |
| 4 | `recordDrift`, `correctDrift` | `False`, `False` | Template. S3 position measurements retained | DEFAULT |
| 4 | `compute_ld` | `exotic-ld` | H26 §3.1.2, F24, C24 | PUBLISHED |
| 4 | `exotic_ld_grid` | `stagger` | H26, Z25 and M26 | PUBLISHED |
| 4 | `minmu` | `0.2` | Template and G395 recipe | DEFAULT |
| 4 | `metallicity`, `teff`, `logg` | Per-star survey values | Existing host-parameter rule | NO-PRECEDENT N13 |
| 4 | `exotic_ld_direc` | Existing survey LD cache | Existing driver | NO-PRECEDENT N13 |

Two caveats about this table:

1. The survey's rolling-median descriptions and Eureka!'s convolved clipping implementation are not mathematically identical. The sigma and box width have published precedents, but the exact algorithm is **N12**.
2. I found only the G395H and G395M sensitivity files in the current `reductions/exotic_ld_data/Sensitivity_files/` directory. The other throughputs will have to be available when these modes are run.

Eureka! 1.4 generates the following ExoTiC-LD mode names:

```text
JWST_NIRSpec_prism
JWST_NIRCam_F322W2
JWST_NIRCam_F444
```

I verified these in the installed `generate_LD.py`. The [ExoTiC-LD data-server listing](https://www.star.bris.ac.uk/exotic-ld-data/Sensitivity_files/) contains both capitalized and lowercase PRISM sensitivity filenames. The documented [instrument names](https://exotic-ld.readthedocs.io/en/latest/views/supported_instruments.html) use `F444`, without a trailing W.

### Preferred clipping overrides

| Visit | `sigma` | `box_width` | Precedent |
|---|---:|---:|---|
| WASP-39b PRISM | 3 | 20 | R23 Eureka!+ExoTEP |
| Kepler-12b | 4 | 10 | K26 supplies threshold, G26/T26 supply window |
| HATS-72b, WASP-6b | 4 | 10 | G26 and T26 |
| WASP-39b NIRCam | 5 | 25 | H26 homogeneous survey fallback |
| HD 189733b | 5 | 25 | F24 A threshold and H26 window |
| HD 209458b | 9 | 25 | X24 threshold and H26 window |
| WASP-80b, both | 4 | 20 | W26 §3.2.2 |

Where threshold and window come from different papers, their *combination* is **NO-PRECEDENT N14**. B23's earlier F322W2 choice of 10σ and 50 integrations is a particularly useful comparison against W26.

## 5.3 Trimming and masks

Use one immutable mask per visit for the joint white fit and all spectroscopic fits. Convert absolute time or phase windows to the original integration indices before deriving the individual masks.

| Visit | Proposed exclusion | Source | Class |
|---|---|---|---|
| WASP-39b PRISM | First 3,000 integrations and HGA integrations 20750–20758 | R23 FIREFLy | PUBLISHED |
| Kepler-12b visit 1 | First 15 min and ten integrations after the HGA event | K26 §2.1 | PUBLISHED |
| Kepler-12b visit 2 | First 15 min | K26 §2.1 | PUBLISHED |
| HATS-72b | No automatic fixed trim, inspect settling | No same-target precedent | NO-PRECEDENT N15 |
| WASP-6b | No automatic fixed trim, inspect settling | L26 does not specify a trim | NO-PRECEDENT N15 |
| WASP-39b F322W2 | No initial trim | A23 negligible LW ramp | PUBLISHED |
| HD 189733b F322W2 | First 30 min and Z25 phase mask | F24 C and Z25 | PUBLISHED |
| HD 189733b F444W | First 30 min | F24 C | PUBLISHED |
| HD 209458b F322W2 | First 1,176 | X24 §2 | PUBLISHED |
| HD 209458b F444W | First 990 | X24 §2 | PUBLISHED |
| WASP-80b F322W2 | No automatic trim or crossing mask | B23 transit, W26 | PUBLISHED |
| WASP-80b F444W | First 75, last 75 and separately determined crossing interval | W26 §3.2.2 and §3.5 | PUBLISHED for end trims, NO-PRECEDENT N16 for spectral crossing mask |

At S5, current Eureka! syntax for the verified numeric windows would be, for example:

```text
# HD 209458b F322W2
manual_clip [[0,1176]]

# HD 209458b F444W
manual_clip [[0,990]]

# WASP-80b F444W before adding the crossing mask
manual_clip [[0,75],[564,639]]
```

The last example assumes the delivered 639 integrations and no prior deletion.

For Kepler-12b, I found the ten-integration HGA masking instruction and approximate phase, but no exact indices. Identify them from the pointing and source-position time series. Do not blindly mask the first ten points following phase 0.01.

For WASP-39b PRISM the FIREFLy integration numbers need a one-index versus zero-index check against the timestamped HGA excursion.

### Important driver consequence

`reductions/driver/white_fit.py` currently reads `mask_white` from Stage 4 and performs its own white-light fit. It does not read the later Eureka! `manual_clip` setting.

Consequently, populating only `manual_clip` would leave the jointly determined orbit exposed to the very integrations that were supposed to be removed.

The same visit mask must reach both paths. This implementation detail is **NO-PRECEDENT N17**.

## 5.4 Common Stage 5

I recommend retaining the existing survey fit, subject to the published exceptions identified above.

| Stage | ECF/EPF setting | Value | Source and evidence | Class |
|---|---|---|---|---|
| 5 | `run_myfuncs` | `[batman_tr,polynomial]` | C24 spectroscopic fitting, H26 §3.1.2, X24 §2 | PUBLISHED |
| 5 | `fit_method` | `[emcee]` | H26, A23, F24 D, C24 | PUBLISHED |
| 5 | `lsq_first`, `lsq_method` | `True`, `Powell` | Template | DEFAULT |
| 5 | `run_nwalkers` | `50` | H26 §3.1.2 white fit | PUBLISHED |
| 5 | `run_nsteps`, `run_nburn` | `3000`, `1000` | H26 white fit | PUBLISHED |
| 5 | Same sampler lengths for spectra | `50`, `3000`, `1000` | Existing survey extrapolation | NO-PRECEDENT N18 |
| 5 | `use_generate_ld` | `exotic-ld` | H26, C24 | PUBLISHED |
| 5 | `limb_dark` | `'quadratic' independent` | H26, C24 | PUBLISHED |
| 5 | `u1`, `u2` | Both `fixed` to S4 values | H26 §3.1.2, “We fix the limb-darkening parameters to those calculated for each spectroscopic bin.” | PUBLISHED |
| 5 | `per` | Fixed catalogue orbital period | H26, X24 | PUBLISHED |
| 5 | `ecc`, `w` | `0`, `90`, fixed | X24 and other circular analyses | PUBLISHED |
| 5 white | `rp`, `a`, `inc`, `t0` | Free | H26 and X24 white-fitting practice | PUBLISHED |
| 5 white | Driver joint orbit | One `a`, one `inc` per planet, one `t0` per visit | C24, K26, M26 and survey rule, precise parameterization below | NO-PRECEDENT N19 |
| 5 spectra | `a`, `inc`, `t0` | `fixed` to planet/visit white fit | H26, X24, W26 | PUBLISHED |
| 5 spectra | `rp` | Free, uniform `[0,0.5]` | Free radius published, bounds from existing driver | NO-PRECEDENT N20 |
| 5 | `c0` | 1, free, uniform `[0.9,1.1]` | Published linear baseline, driver bounds | NO-PRECEDENT N20 |
| 5 | `c1` | 0, free, uniform `[-0.1,0.1]` | Same | NO-PRECEDENT N20 |
| 5 | `scatter_mult` | 1, free, uniform `[0.01,10]` | B23, W26, K26 support noise inflation, exact bounds survey-specific | NO-PRECEDENT N20 |
| 5 | `manual_clip` | Per-visit intervals above | Corresponding sources | PUBLISHED / N16–17 |
| 5 | `multwhite` | `False`, joint fit external | Existing driver | NO-PRECEDENT N19 |
| 5 | `ncpu` | `1` per channel process | Existing driver | NO-PRECEDENT N3 |

For clarity, the intended spectroscopic EPF structure remains:

```text
time_offset   <visit_offset>   'independent'
rp            <white_rp>       'free'         0.0    0.5   U
per           <period>         'fixed'
t0            <visit_t0_rel>   'fixed'
inc           <joint_inc>      'fixed'
a             <joint_a_rs>     'fixed'
ecc           0.0              'fixed'
w             90.0             'fixed'

limb_dark     'quadratic'      'independent'
u1            <S4_u1>          'fixed'
u2            <S4_u2>          'fixed'

c0            1.0              'free'         0.9    1.1   U
c1            0.0              'free'        -0.1    0.1   U
scatter_mult  1.0              'free'         0.01  10.0   U
```

The current driver's complete EPF syntax, including placeholder prior columns for fixed parameters, can be retained.

The adopted model is

\[
F_{\lambda,v}(t)
=
T_{\lambda,v}\left(t;r_\lambda,a/R_\star,i,T_{0,v}\right)
\left[c_{0,\lambda,v}+c_{1,\lambda,v}(t-\bar t_v)\right],
\]

with

\[
\sigma_{\lambda,v,i}^{\rm fit}
=
s_{\lambda,v}\,\sigma_{\lambda,v,i}^{\rm pipeline}.
\]

### Two qualifications

**One orbit per planet.** The existing joint white fitter is documented and implemented for multiple detectors of *one visit*. Its parameter vector contains a single `t0`. Extending it to Kepler-12b and multi-instrument WASP-39b requires a per-visit midpoint vector and shared geometry.

**Linear baseline.** The use of this model after trimming is a real scientific departure for HD 189733b and Kepler-12b. It is classified separately as **N21**. The model itself has abundant precedent.

I would retain the current survey's step-detection procedure as a diagnostic, with the same decision and logging rules. Its exact 10σ statistic and priors are **N22**. A coherent ramp must not be represented by a sequence of fitted steps.

---

# 6. Comparison spectra and what agreement means

## 6.1 Recommended references by visit

| Visit | Primary comparison | Exact product or location | Correction status |
|---|---|---|---|
| WASP-39b PRISM | C24, native-resolution fixed-LD spectrum | Zenodo 10161743, `Fixed_LimbDarkening/NIRSpec_PRISM/bins_scale1.csv` | Prefer without detector dilution correction, restrict to unsaturated region |
| WASP-39b PRISM secondary | R23 Eureka!+ExoTEP and FIREFLy | Zenodo 7388032, Fig. 3. Local FIREFLy 207-point table available | Historical saturation recovery, compare red region separately |
| Kepler-12b visit 1 | K26 ordinary limb-averaged batman visit 1 spectrum | [OSF T654A](https://doi.org/10.17605/OSF.IO/T654A), Fig. 7 | No additional stellar-heterogeneity correction proposed |
| Kepler-12b visit 2 | Same, visit 2 separately | Same archive, Fig. 7 | Same |
| HATS-72b PRISM | None located | No verified comparison spectrum | Cannot perform published-spectrum pass bar |
| WASP-6b PRISM | None located | L26 Table 1 slope is a useful diagnostic | Cannot perform published-spectrum pass bar |
| WASP-39b F322W2 | C24 R100 fixed-LD | Zenodo 10161743, `Fixed_LimbDarkening/NIRCam_F322W2/R100.csv` | No stellar correction |
| WASP-39b F322W2 secondary | A23 adopted Eureka! | Zenodo 7101283, `LW-transit-spectrum-W39b-NIRCam-15nm_Eureka.h5` | Original reduction |
| HD 189733b F322W2 | **Z25 SPARTA** | Fig. 3, NASA Exoplanet Archive | Uncorrected, crossing masked |
| HD 189733b F444W | **Z25 SPARTA** | Same, separate filter group | Uncorrected |
| HD 209458b F322W2 | X24 Eureka! | Fig. 6, Zenodo 10557924, NASA Exoplanet Archive | No stellar correction |
| HD 209458b F444W | X24 Eureka! | Same, separate filter group | No stellar correction |
| WASP-80b F322W2 | B23 fiducial, secondary W26 Pegasus and Eureka! | B23 Fig. 3 and NASA Exoplanet Archive. W26 Fig. 2 | B23 combines two pipelines after an offset, no crossing detected |
| WASP-80b F444W | W26 Pegasus and preferably its Eureka! counterpart | W26 Fig. 2. Numerical archive unverified | Occulted-spot modeled, obtain a masked-only version if available |

### Important local data issues

I checked the existing `published_data/raw/` files directly.

| Local filename suffix | Contents | Assessment |
|---|---|---|
| WASP-39b `5502_1.tbl` | C24 F322W2, 49 points | Good comparison candidate |
| WASP-39b `5502_6.tbl` | C24 PRISM, 147 points | Explicitly labeled **with dilution correction** |
| WASP-39b `5087_1.tbl` | R23 PRISM, 207 points | Original FIREFLy, bin widths missing |
| HD 189733b `5532_1.tbl` | Z25, 53 points | Correct reference, includes duplicated 3.925 μm overlap |
| HD 189733b `5430_1.tbl` | F24, 139 points | Avoid as primary no-correction comparison |
| HD 209458b `5413_50.tbl` | X24 Eureka!, 69 points | Preferred reference |
| HD 209458b `5413_51.tbl` | X24 SPARTA, 69 rows | Independent reference, overlap ambiguity |
| WASP-80b `5432_1.tbl` | B23 fiducial, 113 points | No bandwidth column, requires original bin definition |

Two potentially consequential traps:

1. The local Carter PRISM table includes detector dilution corrections. The corresponding uncorrected archive CSV exists and is preferable.
2. The current `compare.py` identifies a reference bin by wavelength edges alone. In overlapping NIRCam bands the same pair of edges can occur twice in different visits. The reference tables must be separated by filter before the existing matching code is used.

The combined HD 189733b table contains two separate measurements centered at 3.925 μm. Merging them would violate the survey's per-visit offset rule.

For HD 209458b, the Eureka! table contains 0.02 μm widths around the filter overlap, while the SPARTA table has repeated 0.04 μm bins. This merits checking against the original per-filter data files before assigning each measurement to a visit.

## 6.2 Published inter-pipeline agreement

| Dataset | Published result | Meaning |
|---|---|---|
| WASP-39b PRISM, R23 | Four reductions broadly agree. Pre-transit spectrophotometric scatter 676, 725, 815 and 709 ppm | These are light-curve scatter values, not transit-depth residuals |
| WASP-39b PRISM, S24 §5.1 | JexoPipe minus Eureka! above 2 μm, **28 ± 20 ppm** | Excellent red-region agreement despite different reduction pipelines |
| WASP-39b PRISM, C24 | Empirical uniform shift of approximately −177 ppm relative to atmospheric model, persistent wavelength-dependent differences in saturated region | Constant offsets can help redward of saturation. They cannot repair the blue spectrum |
| HATS-6b PRISM, G26 Fig. 2 | Three independent spectra agree on average within 2σ | Real-world precedent under differing LD and systematics models |
| WASP-39b F322W2, A23 | Median comparison with Eureka! **0.87σ**, using the maximum uncertainty of each pair | Direct same-mode inter-pipeline benchmark |
| WASP-39b F322W2, C24 | Fixed-LD native versus lower-resolution comparison approximately **13 ± 17 ppm** | Resolution-dependent LD biases reduced with fixed coefficients |
| HD 209458b, X24 | Weighted mean Eureka! versus SPARTA difference **1.67σ** | Global difference statistic, not a median standardized residual |
| HD 209458b, X24 | Filter overlap agreement 1.9σ Eureka!, 0.37σ SPARTA | Overlap-region scatter and instrumental offsets are expected |
| HD 209458b, M26 | Results robust to alternate reductions and row-correction tests | Qualitative, no single directly equivalent survey metric located |
| HD 189733b, F24 | Four reductions agree in Extended Data Fig. 5 before stellar/nightside corrections | Does not establish equality of corrected and uncorrected products |
| HD 189733b, Z25 | Consistency with Fu, somewhat higher SPARTA depths at 2.4–3 μm | Inspect the blue-end difference explicitly |
| WASP-80b F322W2, B23 | **161 ppm** raw difference between Eureka! and tshirt. Consistency after an offset | Strong direct support for the offset treatment |
| WASP-80b both filters, W26 Fig. 2 | **χ²/dof = 0.14** Pegasus versus Eureka!, **0.12** Pegasus versus tshirt, after offsets | Highly correlated independent reductions of the same photons can agree substantially better than independent-noise expectations |

For the last comparison, W26's v3 also reports different strengths of evidence around the 4.6 μm CS₂ feature among pipelines. Given this survey's sulfur objective, that region deserves its own residual plot and comparison.

The principal direct quotes are:

> “the average residual above 2 µm is 28±20 ppm.”

[S24 §5.1](https://arxiv.org/html/2405.06737v1).

> “The median difference between each transmission spectrum and the Eureka! spectrum is 0.87σ”

[A23, Methods, comparison of transmission spectra](https://arxiv.org/pdf/2211.10489).

These statistics use different definitions. They should not be treated as interchangeable thresholds.

## 6.3 Independent check with the survey's actual statistic

I calculated an additional comparison directly from the two local X24 archive tables, without writing any file.

I selected matching center/width pairs outside the ambiguous filter overlap, excluded 3.86–4.00 μm, converted the supplied percent depths to ppm, and applied the weighted constant-offset calculation from `compare.py`.

| Region | Matched bins | Eureka! − SPARTA offset | Median absolute standardized residual | Beyond 2σ | Median error ratio |
|---|---:|---:|---:|---:|---:|
| Blue, <3.86 μm | 37 | +9.95 ppm | **0.249** | 0/37 | 1.064 |
| Red, >4.00 μm | 25 | +6.99 ppm | **0.379** | 0/25 | 1.115 |

Both regions satisfy the present survey thresholds.

This is a useful empirical control on the viability of your pass bar for NIRCam. It uses the archived rounded values and excludes the overlap, so it is not intended to reproduce X24's own reported 1.67σ statistic.

## 6.4 Should the survey's pass bar change?

I recommend keeping it unchanged initially:

\[
r_i=\frac{d_{i,\rm ours}-d_{i,\rm pub}-\widehat{\Delta}}
{\sqrt{\sigma_{i,\rm ours}^2+\sigma_{i,\rm pub}^2}},
\]

with the survey's existing requirements:

- Median \(|r_i|<0.5\).
- Under 5% of measurements beyond \(2\sigma\).
- Median error ratio within 0.7–1.4.
- One weighted constant depth offset per observation and detector.

These are **survey-specific acceptance criteria**, not a published universal JWST standard.

For genuinely independent Gaussian measurements, the expected median absolute standardized residual is about 0.674. Reductions of the same observation share their photon noise, so considerably smaller differences are realistic. Your G395 validation and the X24 check above demonstrate this.

I would additionally report:

- Offset and residual slope in ppm/μm.
- Mean residual across the individual water, CH₄, CO₂ and sulfur-sensitive bands.
- Residuals against detector column, group count and amplifier.
- Agreement before and after the constant offset.
- Dependence on early-time trim and on the LD prescription.

A coherent group of discrepant points around 4.0 or 4.6 μm warrants investigation even if the median criterion passes.

---

# 7. Required sensitivity checks before production acceptance

These are my proposed diagnostic experiments. They need not alter the mandated production model.

| Dataset | Highest-value comparison | Why |
|---|---|---|
| WASP-39b PRISM | 2.06 μm cut versus 2.0 μm cut, and full-data extraction retained for diagnostics only | Establish sensitivity to residual saturation |
| WASP-39b PRISM | Initial trim 0, 2,000 and 3,000 integrations | Directly reproduces differences among R23 reductions |
| Kepler-12b | Linear versus K26 exponential baseline | Published \(\ln B=13.2\) preference |
| Kepler-12b | Fixed Stagger versus empirical LD-adjusted model | K26 reports significant LD offsets |
| HATS-72b and WASP-6b | Group-count maps, 70% full-well screen, full versus clean spectral domain | No published saturation map located |
| All PRISM | GLBS alone versus GLBS plus odd/even reference correction | Published practice conflicts with the Eureka! warning |
| All PRISM | Optimal ±4 versus ±3 | Direct R23/G26/T26 precedents |
| WASP-39b F322W2 | Built-in wavelength solution versus present WCS | Early calibration error and measurable feature locations |
| HD 189733b | 100 integrations versus 30 min versus longer early trim, with exponential diagnostic | Strong chromatic settling |
| HD 189733b | Row subtraction on/off | Establish residual amplifier dependence |
| HD 209458b | X24 ±8/13 versus M26 ±3/8 extraction | Both are direct published Eureka! analyses |
| WASP-80b F322W2 | B23 versus W26 clipping and detrending | Same extraction, changed analysis |
| WASP-80b F444W | Fixed crossing mask versus Gaussian crossing diagnostic | Published fiducial includes the Gaussian, survey excludes spot modeling |
| Both NIRCam modes | ROEBA versus nominal reduction | B23 demonstrated a 157 ppm depth change |

The most important diagnostics concern **chromatic differences**, since the retrieval already accommodates grey offsets.

---

# 8. Complete list of NO-PRECEDENT choices

This list includes exact implementation choices for which I did not find a matching published prescription. Several are already established by the maintainer.

| ID | Choice | Reason | Published or technically viable alternative |
|---|---|---|---|
| **N1** | Approximate published median PRISM backgrounds with Eureka!'s robust degree-zero fit | Current implementation fits a clipped constant | Implement literal clipped medians externally, or use S24 clipped means |
| **N2** | Leave extra saturation expansion disabled and remove affected columns from the science spectrum | Avoid fitting unreliable short ramps | R23 explicitly defined group masks, or S24 per-pixel group control |
| **N3** | 32 detector workers, per-channel single-process fitting and existing scheduling | Machine and throughput decision | Eureka! template resource settings |
| **N4** | Explicit full `[0,32]` S3 PRISM y window | Preserve all background pixels | Narrower template window if justified by data |
| **N5** | `curvature=None` for PRISM | Nearly horizontal trace and no need to roll background rows | Integer straightening, or well-measured trace-following extraction |
| **N6** | Disable unused S1 NIRCam trace-mask machinery | Prevent inherited G395 settings from affecting NIRCam | Define a proper S1 mask for a GLBS experiment |
| **N7** | Exact HD 209458b and WASP-80b F444W detector crop bounds where the sources do not state them | Retain spectral coverage and omit references | Derive bounds directly from verified wavelength map and throughput |
| **N8** | Gaussian tracking and straightening for HD 189733b production | Homogeneity with other NIRCam reductions | F24 D brightest-pixel center or Z25 median-template tracking |
| **N9** | External Z25 row subtraction combined with F24 D's column subtraction and extraction | Current Eureka! S3 row switch cannot reliably express both operations | Independent SPARTA reanalysis or stock ECF column-only reduction |
| **N10** | Exact WASP-39b 2.06–5.348 μm cut and conservative exclusions for HATS-72b/WASP-6b | Avoid residual saturation and retain the usable red end | E24 2–5 μm, C24's saturated-data exclusion, S24 group control |
| **N11** | Hybrid native/R100 grid implementation, anchoring and final-bin policy | Mandated survey resolution | C24 full native PRISM, K26 two-pixel grid, or native-column fits |
| **N12** | Existing MAD-based noisy-column rejection and exact Eureka! rolling-mean clipping implementation | Approximation of H26 published procedures | Implement literal H26 rolling statistics or individual paper clipping |
| **N13** | Existing archive-parameter selection, LD cache, stellar-grid interpolation and pinned pmap 1535 | Consistency across the survey | Published target-specific stellar parameters and historical contexts |
| **N14** | Combining published clipping thresholds with a different paper's window length | Missing same-target controls | Reproduce exact controls if obtained |
| **N15** | No unconditional initial trim for HATS-72b or WASP-6b | No same-target numerical precedent | Published 15-minute or longer PRISM settling cuts after diagnostics |
| **N16** | Deriving a numerical WASP-80b F444W crossing window from F210M and masking all spectroscopic channels | Satisfy the survey's no-spot-model rule | W26 Gaussian or three-spot fleck treatment |
| **N17** | Common immutable time mask in the external white fitter and S5 | Prevent inconsistent masking of orbital and spectral fits | Perform all fits through a shared masked time-series product |
| **N18** | 50 walkers, 3,000 steps and 1,000 burn-in for every spectral channel | Existing G395 practice, H26 specifies the white run | Paper-specific chains or convergence-selected lengths |
| **N19** | Exact multi-visit joint-white parameterization and standalone fitter | One orbit per planet, separate timing per visit | Published joint fits with external priors, or independent visit geometries |
| **N20** | Numerical prior bounds for `rp`, baseline, `scatter_mult`, geometry and time | Existing survey choices | Paper-specific priors and noise parameterizations |
| **N21** | Linear-only production fits for Kepler-12b and HD 189733b despite published exponential systematics | Maintainer's homogeneous model | K26 exponential settling, F24/Z25 exponential ramp and position terms |
| **N22** | Existing automatic step-detection procedure and exact thresholds | Shared G395 diagnostic policy | Fit only demonstrated events or select models through evidence |
| **N23** | Half-coverage threshold, isolated five-sigma spectral-bin rejection, same-bin pass bar and overlap rules | Explicit survey decisions | Individual published quality criteria or independent-pipeline comparison |

I would record the phase/time transformation for HD 189733b and any cold-start decisions on which stellar grid point to select alongside these choices. The underlying phase boundaries and use of Stagger have published precedents.

---

# 9. What remains unverified

I could establish the published methodological basis for both modes, but there are limits to what the available materials support.

1. **No public transmission spectrum found for HATS-72b or WASP-6b PRISM.** WASP-6b does appear in a published instrument-systematics study. Neither target presently has a verified same-observation spectrum against which the complete survey pass bar can be run.

2. **No numerical WASP-80b F444W spot mask found.** The latest checked W26 preprint describes the masking and the subsequent spot modeling without listing the time limits.

3. **No numerical HGA interval found for the first Kepler-12b observation**, beyond the published duration of ten integrations and approximate phase.

4. **No complete list of R23 Eureka! saturation-column boundaries recovered.** They were selected from the measured uncalibrated data. A generic list would be inappropriate for the other planets.

5. **Only the Bell control-file set and Carter Stage 4 control files were verified as public.** I could not retrieve the full text of the Bell ECFs or inspect every archive's internal contents. The absence of a verified control set does not establish that none exists.

6. **No downloadable numerical W26 F444W transmission table verified.** The published Pegasus comparison also includes occulted-spot modeling. There is no verified masked-only reference in hand.

7. **No raw exposures were reduced or downloaded.** I have checked the local source and the existing published tables, without measuring the actual group saturation, trace positions, corrected wavelength grids or light-curve residuals of these new visits.

8. The proposed recipes are therefore **implementation specifications with checked precedents**, pending actual reduction and validation. The filesystem remained unchanged. A direct PDF streaming attempt was blocked by the sandbox's approval mechanism, and I continued using the supplied paper texts and browser-accessible sources.

## Bottom line

I would begin with **WASP-39b F322W2 and HD 209458b** as the NIRCam known-answer cases, since the exact comparison measurements already exist locally and direct Eureka! publications are available.

For PRISM, begin with **WASP-39b above 2.06 μm**, checked against Carter's uncorrected fixed-LD native-resolution spectrum. Follow with Kepler-12b to test the unsaturated regime and quantify the consequence of the linear-baseline requirement.

The three cases I would treat as requiring explicit review before accepting their final spectra are **Kepler-12b, HD 189733b F322W2, and WASP-80b F444W**. The literature gives specific evidence for systematics or spot treatments that the uniform survey recipe does not completely reproduce.

## The brief this review answered

You are an independent expert on JWST transit data reduction. Read-only: change no file. You may search the web and
read papers; cite only papers you have checked exist (arXiv id or DOI, and the section). Quote the key sentences.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey reduces public JWST transits in-house with
Eureka! 1.4 (jwst 2.0.1) at R = 100 for atmospheric retrievals. NIRSpec G395H/G395M already has a recipe copied from
the BOWIE-ALIGN papers (reductions/RECIPE_USED.md; notes in reductions/recipe_notes/recipe.md). There is no recipe
yet for NIRSpec PRISM or the NIRCam long-wave grism. The maintainer's rule: follow the published papers and the
field's common practice as closely as possible; a setting with no precedent must be named as such.

The visits to reduce (all public, each a transit of the named planet):
- NIRSpec PRISM (SUB512): WASP-39b 1366/4; Kepler-12b 3969/1 and 3969/5; HATS-72b 5924/10; WASP-6b 5924/16
- NIRCam F322W2 grism: WASP-39b 1366/2; HD 189733b 1633/4; HD 209458b 1274/2; WASP-80b 1185/2
- NIRCam F444W grism: HD 189733b 1633/5; HD 209458b 1274/3; WASP-80b 1185/103
Saved paper texts that may help: planets/literature/pdf/*.txt (e.g. hd189.txt, kepler12.txt), and
planets/literature/answers.md; the survey's data rules are in methods.md, section "Data" (R = 100, native bins where
the resolution is below 100; limb darkening fixed from 3D stellar models; a linear baseline; a fitted error
multiplier; no starspot correction, but HD 189733b's F322W2 spot crossing masked in time; one orbit per planet).

Task 1. For each data set above, find the published reduction(s): which pipeline(s), and exactly what they did at
each stage. Say which used Eureka! and whether their control files (ECF/EPF) are public (Zenodo, GitHub, the Eureka!
repository's demo/ERS files). For data sets with no published reduction yet, say so, and name the closest precedent.

Task 2. Establish field practice for these two modes, with citations:
- PRISM: saturation in the brightest columns (how many groups are used, which columns are cut or treated, the rule
  used for WASP-39b), 1/f noise and group-level background for SUB512, the jump step, extraction (aperture, optimal or
  box), wavelength solution issues, binning (native pixel columns or R), limb darkening, the systematics model,
  trimming of early integrations, known problems (e.g. the 2022 wavelength-calibration/flat issues, pre-transit
  slopes).
- NIRCam grism: the detector (long-wave only), 1/f handling with the SUBGRISM64 and SUBGRISM256 subarrays, the
  flat field and wavelength solution, the jump step, extraction, background subtraction, binning, the systematics
  model (linear, exponential ramp), trimming, limb darkening, how the HD 189733b F322W2 spot crossing and the
  WASP-80b spots were masked (give the time windows if published), and whether the short-wave photometry is used.

Task 3. Propose a complete Eureka! 1.4 recipe for each mode as a table: stage | setting (the Eureka! ECF/EPF key) |
value | source (paper, section, quote) | class, where class is PUBLISHED (a named paper states it), DEFAULT (the
Eureka! template default, no paper contradicts it), or NO-PRECEDENT (our choice; say why and what the alternatives
are). Keep the choices as close as possible to the published reductions of the same data sets, and second to the
G395H recipe already in use, so the survey stays homogeneous. List every NO-PRECEDENT item separately at the end.

Task 4. Name the published spectrum each new reduction should be compared with (paper, table or data archive, and
whether a spot-corrected or uncorrected version), and what agreement the field reports between pipelines for that
mode, so we know what counts as "the same".

Say plainly what you could not check or find.
