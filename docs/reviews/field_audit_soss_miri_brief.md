You are an independent expert on JWST transit data reduction. Read-only: change no file. You may search the web and
read papers; cite only papers you have checked exist (arXiv id or DOI, and the section). Quote the key sentences.
Check independently: do not assume the project's notes are right.

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 15 planets reduces public JWST transits
in-house with Eureka! 1.4 (jwst 2.0.1, CRDS context jwst_1535.pmap) at R = 100 for atmospheric retrievals of sulfur.
Rules of the survey are in methods.md ("Data"); the detail is in records/methods_detail.md. NIRSpec G395H/G395M has
a working driver (code/reduction_pipeline/, settings with sources in code/reduction_pipeline/RECIPE_USED.md). Two
earlier audits cover G395, PRISM and NIRCam (records/reduction_recipe_notes/reviews/field_audit_*.md). There is no
audit and no recipe yet for NIRISS SOSS or MIRI LRS. The maintainer's rules: one method for every planet (no
per-planet special case); follow the published papers and the field's common practice as closely as possible; a
setting with no precedent must be named as such; a difficult wavelength range may be dropped only by one rule applied
to every planet.

The installed Eureka! source is at
/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages/eureka (see S1_detector_processing/,
S3_data_reduction/niriss.py, miri.py, optspex.py, background.py); its template control files are at
/home/imalsky/tmp/eureka_src/Eureka-1.4/demos/JWST/. The driver repairs two defects of Eureka! 1.4 that it found on
NIRSpec (records/methods_detail.md "Two repairs of Eureka! 1.4"): the gain-map cut in bright2flux.dn2electrons and the
sigma_clip call in optspex.get_clean. Both are shared code.

The visits to reduce (all public; each is believed to be a transit of the named planet):
- NIRISS SOSS (GR700XD, CLEAR): WASP-39b 1366/1; WASP-96b 2734/2; HAT-P-12b 1281/3; WASP-166b 2062/4;
  WASP-94Ab 5924/4; TOI-1130b 3385/4
- MIRI LRS slitless (P750L): WASP-39b 2783/1; HAT-P-12b 1281/1; HD 209458b 2667/51
Saved paper texts that may help: records/planet_papers/pdf/*.txt (powell.txt, heinke.txt, chubb.txt, radica23.txt,
radica26.txt, mukherjee.txt, wasp96pan.txt, dyrek.txt and others). The published spectra in hand and their sources
are listed in data/published_spectra/manifest.csv.

Task 1. For each of the nine data sets, find the published reduction(s): which pipeline(s) (Eureka!, exoTEDRF /
supreme-SPOON, nirHiss, transitspectroscopy, NAMELESS, FIREFLy, Tiberius, SPARTA, CASCADe, JExoRES, ...), and exactly
what each did at every stage (detector level, calibration, extraction, light-curve fitting). Say which used Eureka!
and whether their control files are public. For HD 209458b 2667/51: our MAST table could not confirm that this
observation contains a transit; say what the observation is (transit, eclipse, phase curve) and what was published.

Task 2. Establish field practice for the two modes, with citations:
- SOSS: 1/f noise (group level or integration level, and how the trace is masked), the background step and the
  scaling of the STScI background model, order 1 / order 2 overlap and whether decontamination (ATOCA) matters for
  transit depths, the wavelength range used from each order, zeroth-order and dispersed field-star contaminants and
  how they are found and masked (F277W exposure), the jump step with few groups, saturation, extraction (box width,
  optimal or box), bad-pixel interpolation, trace position and wavelength solution (PASTASOSS, pupil-wheel angle),
  SUBSTRIP256 against SUBSTRIP96, binning, limb darkening (fixed or fitted; which grids), the systematics model
  (linear, with or without decorrelation or a GP), tilt events, trimming, and known problems.
- MIRI LRS: the first-group and last-group steps, the reset-switch-charge-decay and the 390 Hz and 10 Hz noise
  corrections, the jump threshold, the ramp at the start of a visit (how many integrations are trimmed, exponential
  terms), the "shadowed region" effect at 10.6-11.8 um, the background subtraction (rows or columns, region),
  extraction aperture, the wavelength solution and the known wavelength-calibration updates, the gain value used,
  the usable wavelength range (what blue and red limits papers adopt and why), binning, limb darkening, the
  systematics model, detector odd-even row effects, and known problems.
- For MIRI, look hard at the abrupt drop past 10 um in the WASP-39b spectrum (Powell et al. 2024): what the paper
  says, what its three reductions show, whether other MIRI LRS transmission spectra (WASP-107b, WASP-43b, WASP-17b,
  HAT-P-12b, HD 209458b, GJ 1214b, others) show or exclude the same feature, and what red limit papers adopt. Give
  one rule for the red limit that could be applied to all three planets here, with its justification, and say what
  data-driven test would support it.

Task 3. Say whether Eureka! 1.4 can produce a published-quality SOSS spectrum. Read its niriss.py and template: what
does it do about order overlap, the background step, zeroth-order contaminants and 1/f noise, and what is missing
against exoTEDRF and the other SOSS pipelines? Which published SOSS transmission spectra were made with Eureka!, and
how did they compare with other pipelines? If Eureka! is not adequate, name the pipeline you would use and why.
Also say whether the two repairs above (gain-map cut, median-frame sigma clip) apply to the NIRISS and MIRI paths.

Task 4. Propose a complete Eureka! 1.4 recipe for each mode as a table: stage | setting (the Eureka! ECF/EPF key) |
value | source (paper, section, quote) | class, where class is PUBLISHED (a named paper states it), DEFAULT (the
Eureka! template default, no paper contradicts it), or NO-PRECEDENT (our choice; say why and what the alternatives
are). Keep the choices as close as possible to the published reductions of the same data sets, and second to the
G395H recipe already in use, so the survey stays homogeneous. List every NO-PRECEDENT item separately at the end.
List also every methodological choice of the published reductions that no Eureka! key expresses.

Task 5. Name the published spectrum each new reduction should be compared with (paper, table or data archive, which
pipeline's version), and what agreement the field reports between pipelines for that mode, so we know what counts as
"the same".

Say plainly what you could not check or find.
