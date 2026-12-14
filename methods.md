# The JWST sulfur survey: methods

The one document for the survey: what is done, the rules and why, the checks, the limitations, and what became of
every earlier draft and review. Numbers are tagged [M] measured, [E] estimated or [I] inferred. Run results are
recorded first in vulcan-retrieval notes "Runs" and summarised here. Open work is in `todo.md`.

## This folder

- `methods.md` (this file), `oracle.md` (the goal, and what success and failure are), `todo.md` (open work, not in
  git) and `CLAUDE.md` (how to work in this folder; not written yet) are the only top-level Markdown files. New text goes into this file by topic. The earlier drafts and the outside reviews (decisions log, referee review, methodology and summary
  versions, handoff, planet table, Codex and Gemini reviews with their briefs) are in git history: commit 3d73562,
  folder `methods/drafts/` (`git show 3d73562:methods/drafts/<file>`). This file records what became of each.
- `planets/`: choosing the planets and their numbers: `selection/` (the candidate search, the cuts and the JWST
  data inventory), `parameters/` (host and planet parameters, UV sources, `obliquity/`), `papers/` (paper notes
  and saved papers per planet).
- `specs/`: the spec builder, which writes into vulcan-retrieval.
- `reductions/`: the in-house Eureka! reductions (driver, recipe and its notes in `recipe_notes/`, per-planet outputs
  and their checks). They run on
  daw; the NAS is for production runs and jobs that need a GH200.
- `spectra/published/`: the published spectra as downloaded (`raw/` is not in git). The in-house spectra are in
  `reductions/<Planet>/spectrum/`.
- `checks/`: each check the paper cites, with its script, log and result, grouped by topic: `grid/` (model top and
  bottom, C/O bound), `starts/` (start dependence), `spots/`, `opacity/` (absorber screen, H-, Mie), `sampler/`
  (resolution ladders, error pass, priors review, the HD 189733b run), `model/` (host UV, S/O contrast, the GPU
  end-to-end check). Each has a line under "Checks" here.
- `results/<planet>/`: each finished run's certificate, posterior and figures, copied after its numbers are in
  vulcan-retrieval notes "Runs".
- Run inputs (specs, spectra, chemistry configs, UV files) stay in vulcan-retrieval (`runs/survey/`, `data/survey/`),
  where the code and the NAS read them; never point a spec at this folder.
- Private git repo: commit to main, stage explicit paths; large products stay out (`.gitignore`), and no file over
  50 MB is committed.

## Current state

- Sample (the maintainer decided, from Codex's ranked table of 13 Dec):
  20 planets. Kept from the 14 with specs: WASP-39b, WASP-94Ab, HD 209458b, HAT-P-26b, HD 189733b, HAT-P-12b,
  WASP-15b, HAT-P-30b, WASP-166b, WASP-96b, Kepler-12b, TOI-1130b, NGTS-2b. Added: WASP-69b, HAT-P-1b, WASP-80b,
  WASP-131b, WASP-63b, HATS-72b, WASP-6b. Reserves, in order: WASP-127b (moved out: about 10 % of the star's flux in
  the slit), HAT-P-11b, TOI-4010c, HAT-P-65b, TOI-2031 Ab.
- Data: every planet's NIRSpec and NIRCam spectra come from the in-house reduction (the maintainer decided), the
  four BOWIE-ALIGN planets included. A spec stays INTERIM, on published spectra, until its planet's reductions pass
  (todo). Reduced so far [M, `reductions/<Planet>/compare.json`]: HAT-P-26b, WASP-39b (G395H), HAT-P-12b and
  WASP-166b (G395M) pass the bar; TOI-1130b and WASP-96b (G395H) failed it against their first references, each
  for a cause that was found, and the maintainer decided both use the in-house spectra (see "Data"). All six were
  made with one orbit shared by the two detectors; the maintainer has since decided each detector is fitted alone
  ("Data", Orbit), so all six are rerun before any is final (todo).
- Runs: `hd189733b_all` finished on the interim data; `wasp39b_all` stopped at its 46 h wall, unfinished (n_eff 3538
  of 5000) and with both warm-start warnings raised (vulcan-retrieval notes "Runs" for both).
  Every planet is run once more, on the final data and sample: the big run. It is not launched.

## Planets that could still be added

All numbers [M, `planets/selection/candidates.csv`: the Archive composite values the cuts used, and each public visit
with its catalogue phase]. Each would be one or two more visits to reduce.

Pass every cut, ranked below the 20 (the reserves, in order). The maintainer decided: no reserve is added for now.
The notes are the ranked table's own reasons [I, `git show 3d73562:methods/drafts/sample_ranking_codex_2026-12-13.md`;
not checked again]:

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transits | Note |
| --- | --- | --- | --- | --- | --- |
| WASP-127b | 0.165 | 1422 | 5620 | G395H 2437/1 | was in the sample; about 10 % of the star's flux in the slit; reduced, fails the bar on NRS2 |
| HAT-P-11b | 0.079 | 805 | 4653 | G395H 4105/1, 4105/2 | two bright visits; an active star |
| TOI-4010c | 0.064 | 905 | 4960 | PRISM 5894/1, 5894/2 | blue saturation predicted by the proposal; the ranked table gives 5894/1 to planet b, the search table to planet c: unverified |
| HAT-P-65b | 0.554 | 1824 | 5872 | PRISM 3969/4, 3969/6 | near the hot edge; mass known to 16.5 % |
| TOI-2031 Ab | 0.800 | 1357 | 6490 | G395H 9025/4 | mass known to 28.8 %, and the mass is fixed in a fit |

Pass every cut, but no public visit is confirmed as a transit of the planet (each needs its light curve checked):

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public visits | Catalogue phase |
| --- | --- | --- | --- | --- | --- |
| HIP 67522c (mass is an upper limit) | 0.069 | 917 | 5675 | G395H 2498/1 | -0.32 |
| TOI-849b | 0.132 | 1932 | 5257 | G395M 5967/2, 5967/3, 5967/11 | +0.35 |
| WASP-47b | 1.177 | 1264 | 5565 | G395H 3615/1, 3615/2 | -0.24, -0.19 |

Pass every cut, out by a rule of "Sample" that would have to change:

| Planet | Mass (MJ) | Teq (K) | Host Teff (K) | Public transits | Out because |
| --- | --- | --- | --- | --- | --- |
| WASP-107b | 0.104 | 734 | 4425 | G395H 1224/3, F444W 1185/9 | spot rule (5.2 sigma) |
| WASP-52b | 0.460 | 1301 | 5000 | G395H 3969/3 | spot rule (3.8 sigma on G395H) |
| HAT-P-18b | 0.175 | 847 | 4870 | G395M 5844/1 | spot rule (5.8 sigma on NIRISS) |
| TrES-4b | 0.780 | 1784 | 6200 | G395H 3838/1 | published masses differ by a factor 1.85 |
| WASP-17b | 0.780 | 1546 | 6550 | G395H 1353/3 | needs H-, which the model does not have |
| DS Tuc Ab | under 1.30 | 851 | 5428 | G395H 6670/1 | no measured mass: the Archive's 1.30 MJ is an upper limit |

Miss one cut narrowly, with public data in the band [M, `planets/selection/near_miss.txt`; whether each visit is a
transit is not checked]: host below 4000 K: TOI-3757b (3913 K), HATS-75b (3790 K), HATS-6b (3724 K), TOI-3714b
(3660 K), TOI-5205b (3430 K), all PRISM; above 2000 K: KELT-7b (2041 K, G395H), WASP-19b (2113 K, PRISM); above
2 MJ: NGTS-10b (2.16 MJ, PRISM).

## Guiding principle

- One rule for all planets, never a per-planet special case.
- Extra freedom only where the data can constrain it, always nested so it collapses to the base model.
- Copy published precedent where it exists; otherwise use an objective, stated rule.

## Sample

- Cuts, one rule for every planet: a measured mass (an upper limit does not count) of 0.05-2 Jupiter masses, the
  most precise published value, with no precision
  cut (the maintainer; a 15 % cut, which would drop NGTS-2b, was not adopted); Teq 700-2000 K; host at least 4000 K
  (which keeps TOI-3757b, TOI-3714b, HATS-75b, HATS-6b and TOI-5205b out); public JWST NIRSpec or NIRCam transit data
  over 3.9-4.6 um (the SO2 and CO2 bands). A published spectrum is no longer required: every NIRSpec and NIRCam transit
  is reduced in-house. NIRISS and MIRI only as published spectra.
- Ranked by expected sulfur information (one scale height against the bin error near 4 um), mass precision, wavelength
  coverage and population coverage, never by sulfur detection; upper limits and unconstrained results are kept. The
  sample is frozen before any sulfur result is looked at.
- Only a transit of the named planet counts. Eclipses and other planets' transits never do [M: WASP-39b 5634/1,
  HAT-P-26b 1312/104, HD 189733b 1185/1 and 1274/1 are eclipses; TOI-1130 3385/1 observes planet c;
  `planets/selection/candidates.csv`, phase per observation].
- Starspot rule: see "Starspots".
- Out on their own grounds: WASP-107b and WASP-52b (spots), TrES-4b (published masses differ by a factor 1.85, and the
  mass is fixed), WASP-17b (it needs H-, which the model no longer has), DS Tuc Ab (no measured mass: the Archive's 1.30 MJ is an upper limit, limit flag 1 [M, Archive, 14 Dec 2026]; the search scripts do not read that flag, and the 20 planets and 5 reserves all have flag 0), KELT-7b
  (above the temperature cut), HAT-P-14b (above the mass cut).
- TOI-1130b stays in: 19.8 Earth masses (0.062 MJ) passes the 0.05 MJ floor, as HAT-P-26b (18.6) does.
- Why these cut values, as far as the record goes [I, the drafts in git history]: the host cut keeps M dwarfs out
  because their UV field differs and their spots are stronger (the reason given when GJ 3470b was left out; the
  13 Dec ranking reopened the cut and the maintainer kept it). No derivation of the 0.05 MJ floor is on record: it
  lies under the two lightest planets kept (HAT-P-26b 0.059, TOI-1130b 0.062 MJ), just under Neptune's mass
  (0.054 MJ), and above GJ 3470b (0.044 MJ).
- HATS-72b's G395M visit 2594/1 is not reduced (the maintainer left it to the recommendation): its MAST time span
  (JD 2460263.526-2460263.795) ends 4.5 h before the predicted ingress (mid-transit 2460264.048 from the Archive
  ephemeris, which puts PRISM visit 5924/10 at mid-visit). Its catalogue phase, -0.05, passes the 0.1 rule only
  because the period is 7.3 d [M, MAST times and Archive ephemeris, 14 Dec 2026; its light curve was not inspected].
- HAT-P-18b is out by the spot rule (unocculted spots at 5.8 sigma on NIRISS); WASP-52b at 3.8 sigma on G395H.
- The search, stage by stage [M, `planets/selection/`; Exoplanet Archive composite table and MAST queried 10 Dec 2026]:
  4831 transiting planets were screened; 804 pass the mass, Teq and host cuts (`cuts_1to4.csv`); 30 of them have a
  public JWST transit of the planet over 3.9-4.6 um and 4 more have public data whose phase fits neither a transit
  nor an eclipse (`candidates.csv`, `build_out.txt`). The 34 are: the 20 of the sample, the 5 reserves, 6 out on
  their own grounds (WASP-107b, WASP-52b, HAT-P-18b, TrES-4b, WASP-17b, DS Tuc Ab; below) and 3 never confirmed as
  transits (HIP 67522c, TOI-849b, WASP-47b).
- Teq in the cut is Teff / sqrt(2 a/R*) (zero albedo, full redistribution), from the Archive composite a/R*, or
  a / R* where that is missing. The mass in the cut is the Archive composite value; 116 of the 804 carry a mass
  from a mass-radius relation and 19 have none, and none of those is in the sample. A visit counts as a transit when
  the catalogue phase at its middle is within 0.1 of mid-transit; each reduced visit is then proved from its own
  light curve (`reductions/manifest.csv`).

The sample [M, `planets/selection/candidates.csv` for the numbers, the Archive composite values the cuts used; visits
from MAST, all public on 14 Dec 2026]. 26 visits are reduced in-house. "Not built" marks a planet whose published
NIRISS and MIRI spectra, system numbers and spec are still to make (todo).

| Planet | Mass (MJ) | Radius (RJ) | Teq (K) | Host Teff (K) | In-house visits (program/observation) | Published modes |
| --- | --- | --- | --- | --- | --- | --- |
| WASP-39b | 0.281 | 1.28 | 1149 | 5485 | G395H 1366/3; PRISM 1366/4; F322W2 1366/2 | NIRISS SOSS; MIRI LRS |
| WASP-94Ab | 0.500 | 1.58 | 1502 | 6170 | G395H 3154/1 | NIRISS SOSS |
| HD 209458b | 0.730 | 1.39 | 1451 | 6091 | F322W2 1274/2; F444W 1274/3 | MIRI LRS |
| HAT-P-26b | 0.070 | 0.63 | 993 | 5079 | G395H 1312/3 | none |
| HD 189733b | 1.130 | 1.13 | 1202 | 5052 | F322W2 1633/4; F444W 1633/5 | none |
| HAT-P-12b | 0.211 | 0.96 | 958 | 4650 | G395M 1281/2 | NIRISS SOSS; MIRI LRS |
| WASP-15b | 0.540 | 1.41 | 1650 | 6300 | G395H 3838/4 | none |
| HAT-P-30b | 0.830 | 1.44 | 1635 | 6304 | G395H 3838/5 | none |
| WASP-166b | 0.101 | 0.63 | 1273 | 6050 | G395M 2062/3 | NIRISS SOSS |
| WASP-96b | 0.480 | 1.20 | 1288 | 5540 | G395H 4082/1 | NIRISS SOSS |
| Kepler-12b | 0.432 | 1.75 | 1485 | 5947 | PRISM 3969/1, 3969/5 | none |
| TOI-1130b | 0.062 | 0.33 | 831 | 4360 | G395H 3385/2 | NIRISS SOSS |
| NGTS-2b | 0.740 | 1.59 | 1649 | 6478 | G395H 3838/3 | none |
| WASP-69b | 0.260 | 1.00 | 971 | 4792 | G395H 3712/1 | not built |
| HAT-P-1b | 0.525 | 1.32 | 1347 | 5980 | G395H 5924/8 | not built |
| WASP-80b | 0.538 | 1.00 | 824 | 4143 | F322W2 1185/2; F444W 1185/103 | not built |
| WASP-131b | 0.273 | 1.23 | 1464 | 5990 | G395H 9709/10 | not built |
| WASP-63b | 0.370 | 1.41 | 1529 | 5550 | G395H 5924/9 | not built |
| HATS-72b | 0.125 | 0.72 | 740 | 4656 | PRISM 5924/10 | not built |
| WASP-6b | 0.467 | 1.12 | 1148 | 5438 | PRISM 5924/16 | not built |

The mass a fit uses is the single most precise published one (`planets/parameters/mass_most_precise.csv`), which can
differ from the composite value above (WASP-94Ab 0.452, HAT-P-30b 0.746, HAT-P-26b 0.059 MJ).

The planets that pass the cuts and are not in the sample are listed under "Planets that could still be added".

## Data

The maintainer decided:

- In-house reductions with Eureka! at R100, the BOWIE-ALIGN recipe (Ahrer et al. 2026), of every public NIRSpec
  (G395H, G395M, PRISM) and NIRCam grism transit, for all 20 planets. NIRISS SOSS and MIRI LRS keep their published
  spectra. The four BOWIE-ALIGN planets (HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab G395H) are reduced in-house like the
  rest; their published Eureka! files are the known-answer reference for the pipeline, not an input to a fit.
- Each visit and detector is its own offset group (+-600 ppm, integrated out); the bluest group is the reference.
- Orbit (the maintainer decided: as the BOWIE-ALIGN Eureka! reductions): each detector's white light curve is fitted
  alone for mid-transit time, a/R*, inclination, Rp/R*, baseline and error multiplier, and that detector's
  spectroscopic fits hold its own mid-transit time, a/R* and inclination fixed. What the literature does [I,
  `reductions/recipe_notes/recipe.md`; `reductions/recipe_notes/reviews/field_audit_g395.md`, "What the field does
  with NRS1 and NRS2"]: the BOWIE-ALIGN Eureka! reductions of WASP-15b, TrES-4b, WASP-94Ab, KELT-7b and HAT-P-30b
  fit the detectors separately; one orbit shared by all light curves is the practice of analyses that
  combine several data sets (Carter, May et al. 2024 for WASP-39b; the GJ 1132b papers; the WASP-96b paper). The
  HAT-P-30b paper tested a simultaneous fit: the spectra moved by 32 ppm (NRS1) and 26 ppm (NRS2) with no change of
  shape, which the free offset per group absorbs. The outside review of the recipe recommended the shared orbit;
  the BOWIE-ALIGN practice was chosen. A planet with several visits (WASP-39b, Kepler-12b, HD 189733b,
  HD 209458b, WASP-80b) has every visit fitted alone as well, the simplest rule and the one the public set of
  control files below follows. Papers differ here: the review reports a joint fit of the two visits in the
  Kepler-12b paper and of seven light curves in Carter, May et al. 2024; what the HD 189733b, HD 209458b and
  WASP-80b papers did is not checked.
- Standard settings. Where a published Eureka! control file of the same visit or mode exists, its values are
  used. In hand [M, `reductions/recipe_notes/public_control_files/`, with `compare_settings.log`]: the Stage 1-6
  files of the WASP-39b NIRCam F322W2 reduction of Ahrer et al. 2023, and one public set of Stage 1-5 files for
  the white light curves of 37 systems (a transit-timing study with no spectroscopic fits; 16 of the 26 visits
  here are in it). Not in hand, because Zenodo refuses this machine: the BOWIE-ALIGN files for WASP-15b and
  TrES-4b (records 14779026, 15097695), the WASP-80b F322W2 files of Bell et al. 2023 (8264964), and the Stage 4
  files of Carter, May et al. 2024 for PRISM and F322W2 (10161743). No public control file was found for a
  spectroscopic reduction of G395M, of NIRCam F444W, or of PRISM Stages 1-3.
- Baseline: a line in time, with an exponential ramp added where the white light curve prefers it by a BIC
  difference above 10: one rule for every visit, nested in the base model. The papers on Kepler-12b and
  HD 189733b fit such a ramp, and the public set does on 24 of its 84 fits. The threshold is this survey's.
- Tilt events are found from the trace width and position, as one of the fitting pipelines of the WASP-39b
  G395H paper did (Alderson et al. 2023: a running median of the trace width locates the event, a constant
  offset is fitted after it, and the first affected integration is removed). No guide-star tool is used.
- PRISM saturation: WASP-39b's bins that overlap the partly saturated range, 0.63-2.06 um (Carter, May et al.
  2024), are dropped; no saturated ramp is recovered. For HATS-72b and WASP-6b the range is measured from each
  visit's own saturation flags, and the affected columns are dropped.
- Errors: each spectroscopic light curve's own fitted error multiplier (the pipeline's errors count photon noise only;
  real light curves are about 1.3x noisier). No inflation in the retrieval.
- No starspot correction of any kind. HD 189733b's F322W2 starspot crossing is masked in time, as Fu et al. 2024 and
  Zhang et al. 2025 did: a light-curve cleaning step, not a spot model. WASP-80b's F444W crossing is masked the
  same way; no paper gives its times, so the window is set from the white-light residuals and stated.
- Bins: G395H on the published R100 edges of the HAT-P-30b files; G395M, PRISM and NIRCam at constant R 100, native
  bins where the resolution is below 100. Limb darkening fixed from 3D stellar models. A bin less than half covered is
  dropped; a single bin more than 5 sigma from its six neighbours' median is listed, never dropped (no published
  reduction drops a bin this way).
- Pass bar before an in-house spectrum replaces the published one, after one constant offset per group: median
  |difference| under 0.5 sigma, under 5 % of bins beyond 2 sigma, error ratio 0.7-1.4. HD 189733b is compared with
  Zhang et al. 2025's uncorrected spectrum. A failure stops that planet with a loud error. Its cause is then traced
  with the maintainer, by a test that reproduces the difference or shows which reduction is wrong, and the maintainer
  decides what the planet uses. Until then the planet keeps its INTERIM spec.
- A visit with no published spectrum of the same observation has nothing to pass the bar against (the maintainer
  left this to the recommendation). It is accepted on three checks: its mode's known-answer test passes with the
  same recipe on another planet (G395H: the four BOWIE-ALIGN planets; PRISM: WASP-39b; NIRCam: WASP-39b and
  HD 209458b); an injected spectrum is recovered from that visit; and its light-curve checks are listed (residual
  scatter and how it bins down, the error multiplier, dropped bins). Its result is marked "no published
  comparison". The literature is searched first: published reductions exist for Kepler-12b, WASP-80b, HD 189733b,
  HD 209458b and WASP-39b; none was found for the HATS-72b and WASP-6b PRISM visits [I,
  `reductions/recipe_notes/reviews/field_audit_prism_nircam.md`]; the G395H visits of WASP-69b, HAT-P-1b,
  WASP-131b and WASP-63b are not searched yet.
- WASP-96b (the maintainer decided: in-house, compared with the paper's own Eureka! reduction)
  [M, `reductions/WASP-96b_checks/`]. The paper (arXiv 2604.05049) reduced the visit with exoTEDRF and with Eureka!;
  the first reference was the exoTEDRF table (Zenodo 17065171). Its Eureka! spectrum is public only as a vector
  figure, read back here (the same reading returns the exoTEDRF table to 0.0 ppm). Against it: 0.08 / 0.39 sigma and
  error ratio 1.03 / 1.01 on NRS1 / NRS2 (NRS2 approximate: its bins sit a quarter bin from ours). The paper's own
  two reductions fail this bar against each other as ours did (error ratio 1.45 / 1.60, 0.55 sigma on NRS2). Open:
  our depths are 48 / 124 ppm above the exoTEDRF table; the orbits account for -27 ppm and limb darkening for
  +14 ppm, so the rest is unexplained. The free offset per group absorbs it.
- TOI-1130b (the maintainer decided: in-house, compared with the published errors times the paper's own inflation)
  [M, `reductions/TOI-1130b_checks/`]. The tabulated errors of Barat et al. 2026 (arXiv 2605.02036) carry no
  inflation: ours without the fitted multiplier are 1.02 times theirs on both detectors. Their retrieval has a
  reduced chi-square of 1.9 on those errors and 1.01 with a fitted inflation, so that term is near sqrt(1.9) = 1.38;
  our fitted multiplier is 1.38 / 1.45. With their errors times 1.38: 0.46 / 0.44 sigma, error ratio 1.01 / 1.08.
  Tested and ruled out as the cause: their common-mode method (error ratio 1.04 / 1.01) and fitting at native
  resolution before binning (1.04 / 1.02). Not tested: their 4 sigma jump threshold and 8-pixel aperture.
- A replaced published file moves to `superseded_published/` in its data folder; no spec names one.
- Where two modes overlap, the one with smaller errors over the overlap is kept and the other cut at the handoff
  (keeping both was rejected: mode-to-mode offsets can depend on wavelength). Every fit starts at 1.02 um (a 1.6 um
  edge would lose the 1.15 and 1.4 um water bands and the haze slope).
- Resolution: in-house modes at R100, published modes as published, as Dubey et al. 2026. Rebinning published spectra
  to R100 was rejected (BOWIE-ALIGN reach R100 from raw data; Davey et al. 2025 find cloudy spectra lose information
  when binned). A common grid is for plots only.
- System numbers: host from the Exoplanet Archive composite table; planet mass and a/R* from the single most precise
  Archive measurement. That a/R* sets Teq, the irradiation and the stellar flux in a fit; an a/R* fitted from a
  white light curve is used only inside the reduction (the maintainer left this to the recommendation).
- The HAT-P-30b check [M, `reductions/HAT-P-30b_checks/`]: with the fitted error multiplier (1.29 / 1.33 on NRS1 /
  NRS2) the bins agree with the published ones to 0.25 / 0.32 sigma; an injection is recovered unbiased. A common +12
  ppm comes from the white-light orbit (1 sigma of its errors) and goes into the free radius. Two bins that moved under
  a newer pipeline were one hot pixel per detector, flagged by the current reference files (CRDS pmap 1535).

## Model

Same for every planet.

| Parameter | Prior | Basis |
| --- | --- | --- |
| Metallicity | 0.1-300x solar, log-uniform about 10x | maintainer; room for the Neptune-mass planets |
| C/O | 0.025-0.70, uniform in C/O | maintainer; the shape of Ahrer et al. 2026 |
| S/O | x0.01-100 solar, log-uniform | the science target |
| Kzz, constant | 1e7-1e12 cm^2/s, log-uniform | maintainer |
| Guillot Tirr | 0.4-1.4 x sqrt(2) Teq | kept wide: 1D limb fits run cooler than Teq; no reweight |
| Guillot log10 kappa_IR | -4 to 1 cm^2/g | maintainer; -4 is Line et al. 2013's floor |
| Guillot log10 gamma | -3 to log10 2 | mild inversions allowed |
| Guillot Tint | 200-700 K | floor of Welbanks et al. 2024's grid; top Thorngren et al. 2019 |
| Radius at 1 mbar | +-20 % | as Ahrer et al. 2026 |
| Power-law cloud | log10 kappa -7 to 1 at 3.5 um, slope 0-6 | every planet |
| Mie cloud | log10 mass fraction -11 to 0, log10 radius -3 to 1 um, width 0.5 | planets with MIRI only |
| Offsets | +-600 ppm per group, integrated out | measured JWST offsets reach 282-482 ppm |
| Mass | fixed | maintainer |

- Chemistry: VULCAN 3 with the 2025 SNCHO network, 100 bar to 1e-8 bar, rtol 0.2, 10000-step cap; RT over 100
  layers from 10 bar to 1e-8 bar, correlated-k on ExoMolOP tables plus a HITRAN-built CS2 table.
- Host UV (the maintainer decided): the host's own MUSCLES spectrum, else the MUSCLES star nearest in Teff, scaled to
  sigma Teff^4 with a blackbody tail. The papers' composites (Tsai et al. 2023 for WASP-39, Moses et al. 2011 for
  HD 189733) are not used: they are proxies too (Moses et al. 2011 is eps Eri's UV with solar/10 above).
- Clouds (the maintainer decided): the power law on every planet; a planet with MIRI in its fit also gets one Mie
  condensate (`powerlaw_mie`), the material its MIRI paper reports, else MgSiO3 (WASP-39b and HAT-P-12b MgSiO3,
  HD 209458b Mg2SiO4). Reason: cloud freedom moves S/O; on WASP-39b the cloud law alone (a deck against the power
  law) moved S/O from x0.17 to x2.70 [M, vulcan-retrieval notes "Runs"]; this matches Dubey et al. 2026's practice.
- Geometry: one 83 deg terminator column (f_diurnal 1.0) for every planet, a stated limitation (see "Limitations").
- No H-: removed from the model; below about 1800 K it is far too rare to matter [E, Saha].
- T-P: Guillot, because Kzz is read where the chemistry freezes out. A profile outside the opacity tables is
  rejected, never clipped; 47-73 % of prior draws survive [M], and each report gives the fraction.
- Chemistry bottom 100 bar with Tint at least 200 K: a 10 bar bottom moved the spectrum by up to 583 ppm (WASP-39b);
  at Tint 300 K and above a 1000-bar bottom changes it by at most 10 ppm, at 100 K by up to 388 ppm [M]. The cold
  corner (Tint 200 K, lowest kappa, strong mixing) is accepted as somewhat wrong (the maintainer: the upper atmosphere
  matters more).
- Sulfur chemistry: the 2025 SNCHO network includes the H2CS (CH2S) mechanism that makes CS2 [M, the network file's
  header and rows], which answers the decisions log's question on cool methane-bearing planets.
- High C/O: an unphysical chemistry start is rejected and counted, never silently wrong; the corrected start cuts these
  failures to 1.7-5 % [M].

## Sampler and warm starts

- nautilus, 1000 live points (nautilus's default is 2000): on a known-answer test a separate peak narrower than about
  1 % of a prior's width is missed at 1000, 2000 and 3000 live points alike, so more live points buy nothing [M, 40
  runs]. Stated as a limitation. No repeat seeds.
- Warm starts: each solve continues from the nearest certified column, so the likelihood can depend on the order.
  Two certified steady states, 39-69 ppm apart, appeared in 4 of 41 WASP-39b exploration draws [M].
- The end-of-run cold re-check (about 200 weighted rows re-solved cold; warns above 0.1 sigma) stays on every run: it
  is the only per-planet evidence against a start bias, and it cost 2.2 % of HD 189733b's wall time [M, 1187 s of
  14.4 h]. It warns loudly rather than aborts, because the check itself scatters by about 0.07 sigma (WASP-107b
  rechecks); there is no campaign-wide launch gate (Codex's review; the maintainer had asked whether it could go).
  HD 189733b: 197 of 200 certified cold, worst shift 0.009 sigma [M].

## Starspots

- No starspot term and no cloud fraction in any fit (the maintainer): the free offsets absorb the grey part of any
  unocculted-spot signal. No JWST population study fits one (Dubey et al. 2026; Ahrer et al. 2026) [M, the papers].
- A planet is dropped if its own JWST paper prefers an unocculted-spot solution at about 3 sigma or more on the data
  we fit: WASP-107b (5.2 sigma, unverified) and WASP-52b (ln B 5.7) are out.
- The recheck of the 14 [M, `checks/spots/starspots/results.csv`; each paper's own passage on stellar contamination read
  in full text, or two term sweeps of the full text finding none]: no paper prefers unocculted spots at 3 sigma or more
  on the data we fit, so none is dropped. WASP-107b's 5.2 sigma is confirmed (delta ln Z 11.62, NIRISS only,
  arXiv:2505.20588). Tested and passing: HAT-P-26b (ln B 0.28), HAT-P-30b (Bayes factor 1.65), WASP-94Ab (TESS bound,
  6 ppm or less), Kepler-12b (ln B -1.6 on the two-visit mean; spots varying between visits ln B 2.2-3.3, about
  2.6-3.1 sigma, against varying clouds at 5.7-6.5), WASP-96b (no number; 5 % spots at 3900 K "cannot be ruled
  out"). Not tested by their papers: WASP-39b, TOI-1130b, NGTS-2b, WASP-15b, WASP-127b, HD 209458b, HAT-P-12b
  (unocculted untested; an occulted spot in the NIRISS light curve is preferred at delta ln Z 8.85), WASP-166b (argued
  only). The maintainer keeps HAT-P-12b and TOI-1130b with no extra analysis.
- The residual a spot leaves after one free constant per group [E, PHOENIX, spots only, Rackham et al. 2019 mean
  coverage for the spectral type, then twice it; an upper bound, since the free cloud slope can absorb a smooth
  signal; `checks/spots/starspots/tls_residual.py`]: chi-square at most 7.4 over 180 bins (WASP-39b) at the mean coverage on
  every planet but HD 189733b, and the SO2 band moves under half its band error everywhere (at most -17 ppm against
  57 ppm, HAT-P-12b). At twice the coverage WASP-39b and HAT-P-12b reach chi-square 30 and 16, nearly all on NIRISS
  as a slope.
- HD 189733b is the exception: at the mean coverage chi-square 42 over 139 bins, and the H2S band moves -20 ppm
  against a 6 ppm band error, a slope across F322W2. Its paper applied a fixed spot correction (Fu et al. 2024: 1 %
  and 2.7 % dimming, 4250 K spots) rather than fitting one, which the rule's wording does not cover. The maintainer keeps
  it: the crossing masked, the -20 ppm H2S leak stated, and its S/O flagged as the most spot-exposed in the sample.
- Methods wording (proposed): "We fit no stellar-contamination term; a planet is excluded when its own JWST analysis
  prefers unocculted spots or faculae at 3 sigma or more on the data we fit (WASP-107b, WASP-52b). For the remaining
  hosts, a spot signal at the Rackham et al. (2019) coverage for the spectral type, computed with PHOENIX spectra and
  one free constant per instrument group, shifts the 4.0-4.1 um SO2 band by under half its band-mean error."

## Checks

- HD 189733b, interim data [M, vulcan-retrieval notes "Runs"]: S/H 35.2 [23.4, 55.4] x solar; S/O tracks Tirr
  (correlation 0.80; S/O 5.4x in the coolest Tirr quarter, 13x in the hottest); the sulfur signal is H2S (175 ppm,
  5.7 sigma at 3.78 um, when left out), then SO2 (52 ppm, 2.0 sigma).
- Host UV on HD 189733b [M, `checks/model/uv_sensitivity/`]: 200 weighted posterior rows re-solved cold with the
  Moses et al. 2011 file, 197 certify; reweighted (n_eff 112), s_o moves -0.01 sigma, lnZ -0.06, lnKzz +0.12, Tirr
  +0.03, the cloud parameters -0.07; the binned depth by at most 0.36 sigma. The UV rule stands; this is the stated
  bound.
- S/O contrast at one state per planet (three cold solves at S/O 0.1x, 1x, 10x) [M, `checks/model/so_recovery/`]: tried
  and not adopted. The chi-square between them depends strongly on the state (WASP-39b 0.1x against 1x: 16.4 at one
  state, 2.6 at another), and HAT-P-26b, Kepler-12b and WASP-127b did not certify at the prior midpoint. The
  maintainer dropped it as a gate; S/O is classed after the runs.
- Opacity: CS2 is on daw and the NAS [M, md5 equal]. The leave-one-out absorber screen, the RT test to 12 um and the
  injection tests are open (todo).

## Reporting

- Per planet: metallicity, C/O, S/O, Kzz, S/H beside S/O, the S/O-Tirr correlation, the cold re-check numbers, chi-
  square per instrument. On the MIRI planets, s_o against log10X_mie from the posterior.
- S/O is classed measured, limit or unconstrained by how far its posterior narrows from the prior, defined in the
  paper (the maintainer: not fixed ahead).
- The numbers describe the photospheric gas; oxygen locked in deeper clouds is not counted. Population claims apply
  to this selected sample. No spin-orbit comparison (the maintainer dropped it: among the hot hosts it is confounded
  with the UV proxy).

## Limitations (state in the paper)

- One 1D 83 deg limb: dayside geometry moves the SO2 band by -122 ppm (3.8 sigma), two limbs at +-150 K by -98 ppm
  (3.7 sigma) on WASP-39b [M, fixed-parameter checks].
- Teff-matched UV proxies ignore activity: HD 189733's (HAT-P-26) is 0.15-0.26x the published flux below 200 nm;
  WASP-39's (TOI-193) 2.4x at 10-121 nm and about 0.65x at Lyman alpha and 122-200 nm [M].
- HSO has no line list anywhere (it reached 2.4e-4 on WASP-39b in a withdrawn fit).
- CS2's table is built from 296 K HITRAN lines, a lower bound at 800-2000 K; the report's 1e-4 unmodelled-VMR check is
  too loose for CS2 (1e-5 adds about 420 ppm at 4.5-4.7 um [M, vulcan-forward]).
- Room-temperature UV cross sections; solar, not host, element ratios; a diagonal likelihood; the fixed mass (+1 sigma
  moved CO2 by 3.9 sigma on WASP-39b).
- The five planets above 1500 K (HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab, WASP-63b): S/O may be a limit only.
- HD 189733b's spot leak: up to -20 ppm on the H2S band at a typical spot coverage [E].
- Planets whose papers never tested for spots (WASP-39b, TOI-1130b, NGTS-2b, WASP-15b, WASP-127b, HD 209458b,
  HAT-P-12b), bounded by the residual above.
- A separate posterior peak narrower than about 1 % of a prior's width can be missed.

## The decisions log (10 Dec) and what became of it

The log planned 18 planets with a fitted spot term, metallicity to
1000x, Tint 100-550 K, a 10 bar to 1e-9 bar chemistry grid and Mie on five MIRI planets. This file replaces it. Its
rules that still hold are under "Data" and "Model" (reductions, R100, overlaps, blue edge, system numbers, offsets,
UV, occulted crossings). What changed, and its nine open questions:

- Sample: 18 planets became 16, then 14 (HAT-P-1b and WASP-80b not built; WASP-107b and WASP-52b out by the spot
  rule; TrES-4b out on mass; WASP-17b out with H-), and is now 20 (see "Sample").
- A fitted unocculted-spot term on every planet: replaced by no spot term and the spot rule (the maintainer).
- Metallicity to 1000x: now 300x. Tint 100-550 K: now 200-700 K. 10 bar bottom: now 100 bar.
- Mie on five MIRI planets: three remain (WASP-107b and WASP-17b left the sample).
- Population trend by reweighting each posterior over its sampling prior: kept (see "Reporting").
- Injection tests on WASP-39b and one G395H-only planet: now three truths on WASP-39b (todo).
- Q1 Mie material: the MIRI paper's, else MgSiO3. Q2 CH2S chemistry: in the 2025 network (see "Model"); WASP-80b's
  CS2 now has a table and it is in the sample. Q3 spot fraction across visits: moot, no spot term. Q4
  published NIRISS and MIRI geometry: they keep their authors' reductions; each visit and detector has its own offset.
  Q5 H-: removed from the model. Q6 C/O range: 0.025-0.70, uniform, with failed starts counted. Q7 Guillot priors:
  the table under "Model". Q8 offset reference: the bluest group. Q9 GJ 3470b: out (0.044 MJ, below the 0.05 MJ cut,
  and an M-dwarf host under 4000 K [M, `planets/selection/near_miss.txt`]).

## The referee review (10 Dec) and what became of it

The review made 17 points on the methodology of that day.

1. C/O-edge start failures bias C/O and Kzz: fixed. The corrected start cuts failures on 100 bar columns to 1.7-5 %
   [M]; a fallback restart from equilibrium was tried and dropped (it rescued 2 of 11 and made the likelihood depend
   on the route). A note of 10 Dec proposed that fallback.
2. HD 189733b's spot-corrected spectrum: the in-house reduction applies no correction, masks the spot crossing, and is
   checked against Zhang et al. 2025's uncorrected spectrum; after the offsets a spot leaves chi-square 28 over 139
   bins [E].
3. Activity-blind UV proxies: the rule stays (nearest Teff); the size is a stated limitation, and the HD 189733b
   re-solve moved s_o by -0.01 sigma (200 rows).
4. Dropping WASP-17b for sampling: it was dropped instead because H- left the model.
5. 1000 live points provisional: the known-answer test (40 runs) shows more live points do not find narrower peaks;
   the limit is stated; no repeat seeds (the maintainer).
6. Selection on coverage and activity: claims apply to this sample only; the planets whose papers never tested for
   spots are named.
7. No numerical-accuracy threshold: every likelihood entry is VULCAN-certified at the stated rtol and cap, and every
   run re-solves about 200 posterior rows cold at its end.
8. Profiles outside the opacity tables: rejected, never clipped; each report gives the surviving prior fraction
   (47-73 % [M]).
9. The 10 bar boundary: the bottom moved to 100 bar; the cold corner is accepted.
10. No two-limb injection: not adopted; one 1D limb is a stated limitation (two limbs at +-150 K move SO2 by -98 ppm).
11. CS2 completeness and broadening: a stated limitation (296 K lines, a lower bound at 800-2000 K; air broadening).
12. Condensate oxygen: the numbers describe the photospheric gas; stated.
13. Single-bin clipping: kept as a rule (a bin more than 5 sigma from its six neighbours' median is dropped and
    listed); it removed two bins, both WASP-17b's, now out of the sample.
14. Variance contraction: named so, and read with the weight near each prior edge.
15. Chi-square calibration: reported as descriptive only, with the offsets counted as fitted freedom.
16. Citations: Ahrer et al. 2026 support the uniform C/O shape, not our edges (stated); WASP-69b's NIRCam visits are
    eclipses (stated); the HITRAN version in Triantafillides et al. 2026 is unverified.
17. Counts and coordinates: the sample counts are stated per stage.

## The other reviews and what became of them

- Gemini review of four decisions (10 Dec): starspots
  (it rejected keeping WASP-107b on a single-bin residual: WASP-107b is now out by the spot rule); H- (it agreed with
  a temperature gate: H- has since left the model); C/O uniform from 0.025 (agreed; its caveat on the sub-unity upper
  edge is the stated 0.70 edge); the Guillot infrared-opacity range (agreed; rejected profiles are reported as the
  surviving prior fraction).
- Codex methodology review and sample ranking (13 Dec): adopted as recorded under "Sample" and "Checks".
- Codex answers to the decisions log's open questions (10 Dec): its
  answers fed the settled items listed under the decisions log above.
- Codex on the end-of-run cold re-check (13 Dec): keep it on every
  planet, warn and report, no campaign-wide gate (see "Sampler and warm starts").
- A Codex review of the reduction driver (10 Dec) returned no answer.
- Old vulcan-retrieval scratch paths to this material are links here, until its notes are repointed (todo).

## Decided, not reopened

Fixed mass; no error inflation in the retrieval; no spot term or cloud fraction; Guillot profile; the 2025 SNCHO
network; 100 RT layers, 10 bar to 1e-8 bar; count_max 10000, rtol 0.2; warm starts; Kepler-12b on diagonal errors;
offsets +-600 ppm; the wide Tirr prior; the host-UV and cloud rules above; one 83 deg column.

## Not adopted

- A per-planet S/O contrast gate before the runs (state-dependent; see "Checks").
- A reweight to a narrower Tirr prior.
- A spin-orbit comparison.
- RT-ladder reruns per planet (the existing ladders pass their criterion), repeat seeds, a second HD 189733b fit on
  Zhang et al. 2025's spectrum, Mie on/off runs, wider absorber-screen states and a cold-corner test (the maintainer).
- The papers' composite UV spectra; Mie in place of the power law.
