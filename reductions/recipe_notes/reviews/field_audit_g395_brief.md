You are an independent expert reviewer of a JWST transit data-reduction recipe. Read-only: change no file. You may
search the web and read papers; cite only papers you have checked exist (give the arXiv id or DOI and the section).

Project: /home/imalsky/VULCAN_Project/sulfur_survey_paper. A survey of 20 giant exoplanets reduces every public
NIRSpec (G395H, G395M, PRISM) and NIRCam grism transit in-house with Eureka! 1.4 at R = 100, to get homogeneous
3-5 um transmission spectra for atmospheric retrievals. The maintainer's rule: follow the published papers and the
field's common practice as closely as possible; every departure must be known and justified.

Read:
- reductions/RECIPE_USED.md        every setting now in use (G395H, then "Survey reductions", then G395M), with a
                                   source key per setting (R = BOWIE-ALIGN paper text, D = Eureka! demo default,
                                   C = our own choice, M = maintainer decision, P = per-target table)
- reductions/recipe_notes/recipe.md  what the BOWIE-ALIGN Eureka! papers state, with quotes, and the gaps they leave
- reductions/recipe_notes/downloads/ the saved paper texts (arXiv ids in the file names)
- reductions/driver_dev/           the driver (reduce.py, white_fit.py, compare.py, templates/*.ecf, *.epf, targets.toml)
- methods.md, section "Data"       the survey's data rules
- planets/literature/pdf/*.txt     other saved paper texts

Task. Independently establish what the field does for NIRSpec G395H and G395M transit reductions (the BOWIE-ALIGN
papers; the JWST ERS WASP-39b papers; other published Eureka! NIRSpec BOTS reductions; and, where Eureka! practice
is thin, ExoTiC-JEDI / Tiberius / FIREFLy practice). Then audit our recipe against it, setting by setting.

For EVERY setting and decision in RECIPE_USED.md and in the driver's templates (do not skip the small ones), give
one row: setting | our value | what the papers/field do (with citation) | class | likely effect on an R = 100
depth (ppm or fraction of a bin error, and whether it is wavelength-dependent) | recommendation.
Classes: MATCHES (a named paper does the same), COMMON (field-typical though our source paper is silent),
SILENT (no paper states it; our choice is reasonable), AGAINST (the field does something else, or it is unusual).

Be sure to cover, with your own judgement and evidence:
1. One orbit (a/R*, inclination, mid-transit time) shared by NRS1 and NRS2 in a joint white-light fit, and shared
   by all visits of a planet, against fitting each detector separately. What do most papers do? What is best
   practice when the aim is a homogeneous spectrum for retrieval?
2. Limb darkening fixed to ExoTiC-LD Stagger 3D quadratic values per bin, against fitting one or both coefficients.
3. A fitted error multiplier per light curve (Eureka! scatter_mult) against other error treatments.
4. Mirror tilt events and exposure-boundary jumps: how papers identify them (by eye, guide-star data, trace
   position/FWHM) and model them; is any automatic residual search published? Our current automatic step search
   was reviewed and found unsafe (blind at ingress/egress; can refit one jump). What should a survey do instead
   that follows precedent?
5. jwst 2.0.1 with CRDS pmap 1535 against the versions the papers used; known changes that move G395H spectra.
6. Stage 1: jump threshold 10, group-level background subtraction with trace mask, bias correction "smooth"
   group 1 window 30, ramp fit; Stage 2: skipped photom, flat field, wavecorr, extract_1d.
7. Stage 3: optimal extraction half-width 4, background half-widths 8/10, median column background, outlier
   thresholds, curvature correction, window choices; Stage 4: outlier clipping, MAD column mask, R = 100 bins on
   the published HAT-P-30b bin edges for every G395H planet; half-covered bins dropped.
8. Stage 5: linear-in-time baseline only, no trimming of early integrations, e = 0 and fixed period, uniform
   priors, emcee 50 walkers x 3000 steps with 1000 burn-in (is that converged for these fits?), geometry fixed in
   the spectroscopic fits.
9. G395M: NRS1 only, constant R = 100 from 2.88 um, the seven "C" choices at the end of RECIPE_USED.md. What did
   the published G395M reductions of HAT-P-12b (program 1281) and WASP-166b (program 2062) do?
10. The pass bar against published spectra (median |diff| < 0.5 sigma, < 5 % of bins beyond 2 sigma, error
    ratio 0.7-1.4): is this a reasonable acceptance test by the field's standard of pipeline-to-pipeline agreement?
11. Anything the field routinely does that this recipe lacks (e.g. 1/f treatment details, time-series outlier
    rejection, Allan-variance checks, x/y or FWHM decorrelation, multiple independent pipelines).

Form of the answer: (a) a short verdict; (b) the list of AGAINST items ranked by expected effect on the spectrum,
each with the citation and the fix that would bring it in line; (c) the full table; (d) what you could not check.
