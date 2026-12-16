You are an independent expert on JWST transit light-curve fitting. Read-only review: change no file.

Context. A uniform in-house reduction of 15 hot giant planets (JWST NIRSpec G395H/G395M/PRISM, NIRCam F322W2/F444W,
later NIRISS SOSS and MIRI LRS), all with Eureka! 1.4, for an atmospheric retrieval survey of sulfur. Host stars run
from about 4100 K (WASP-80) to about 6500 K. The NIRSpec recipe is tied to one fully published reduction, the
BOWIE-ALIGN Eureka! reduction of WASP-15b (Kirk et al. 2025, Zenodo 14779026). Rule of the project: one method for
every planet, taken from published practice; a setting of ours that differs from the baseline stays only when a test
shows the baseline's value is defective.

The open choice: quadratic limb darkening in the spectroscopic (R = 100) channel fits.
- Ours now: u1 and u2 both fixed per bin to ExoTiC-LD values (Stagger 3D grid).
- The baseline's files: u1 fixed to ExoTiC-LD, u2 free (uniform 0-1) in the NRS1 parameter file; the published NRS2
  products were made with u2 fixed; the paper says u2 is free in all fits.
- The other fully published recipe we reproduced (Mayo et al. 2025, WASP-166b G395M) fits both coefficients.

Measured here on WASP-15b (same light curves, same least-squares recipe, published orbit; file
records/reduction_checks/baseline_w15/limb_step.log, script limb_step.py beside it), fixed-u2 depth minus free-u2
depth, in the published bin errors:
- NRS1: mean -18.0 ppm (2.0 sigma of the mean), rms 20.3 ppm, largest bin -57.6 ppm (1.30 sigma, 3.561 um);
  fitted u2 minus model u2: median -0.030, range -0.128 to +0.021.
- NRS2: mean +0.2 ppm, rms 27.1 ppm, largest bin -50.4 ppm (0.71 sigma); fitted minus model u2: median +0.008,
  range -0.085 to +0.193.
Each fit in the retrieval has a free constant offset per detector, so a constant shift costs nothing; a
wavelength-dependent shift does.

Files you may read (paths from this folder):
- methods.md and extensive_methods.md (the survey's rules; "Where a setting comes from"),
- records/reduction_checks/results.md (entries "WASP-15b baseline", "Setting steps on WASP-15b", "WASP-166b replicas"),
- records/reduction_recipe_notes/reviews/ (earlier audits of what the field does),
- records/planet_papers/pdf/*.txt (saved paper texts),
- data/published_spectra/raw/zenodo_14779026/extraction_input_files/Eureka_r1/Eureka_WASP-15b_control_files/.

Questions. Answer each in short plain sentences, and say how confident you are.
1. What does the field do for limb darkening in JWST transmission spectroscopy of hot giants at 3-5 um, per mode
   where it differs (G395H/M, PRISM, NIRCam, MIRI LRS, SOSS)? Name papers. Distinguish: both fixed to a model; one
   fixed and one free; both free (with which priors or parametrisation); empirical from the white light curve.
2. Check the measurement above for mistakes in method (read limb_step.py). Is a -0.03 median offset of fitted u2 from
   the Stagger value on NRS1 physically expected, or more likely a degeneracy with the fixed orbit or the baseline?
3. For this survey, which single rule do you recommend for every planet and mode: (a) both fixed, (b) u1 fixed and u2
   free as the baseline paper states, (c) both free? Consider cool hosts where 3D models are less tested, grazing or
   high-impact-parameter transits, low signal-to-noise bins, and that the white-light orbit is fitted per detector
   and then held fixed. State what test would settle it, cheaply, on data we hold.
4. Does the choice risk a wavelength-dependent bias across the SO2 band at 3.9-4.1 um, or mainly a constant offset?
5. Anything else in how limb darkening is handled that looks wrong or unusual.
Give the answer as numbered points, under 700 words.
