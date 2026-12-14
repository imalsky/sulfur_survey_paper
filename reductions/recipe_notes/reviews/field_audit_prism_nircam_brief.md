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
