You are a referee for a homogeneous JWST transmission-spectrum survey of ~19 giant exoplanets (Teq about 700-1800 K),
fitted with one photochemical retrieval model per planet to measure S/O, C/O, metallicity and Kzz. The guiding
principle: one rule for all planets, never a per-planet special case; extra freedom only where the data can constrain
it, nested so it collapses to the base model; copy published precedent where it exists, otherwise use an objective,
stated rule. Spectra are cut at 1.02 um on the blue side. Judge four decisions and say plainly where you disagree.

1. Unocculted starspots (transit light source effect). Decision: no stellar-contamination term in any headline fit; a
   free grey offset per instrument group absorbs the grey part. Precedent cited: a 20-planet JWST population retrieval
   (Dubey et al. 2026) and a 7-planet G395H survey of hot Jupiters around F stars (Ahrer et al. 2026) fit none. Rackham
   et al. 2019 give covering fractions of about 0.1% for F dwarfs and 2-4% for late-K dwarfs.
   The hard case is WASP-107b (K6 host). A NIRISS SOSS analysis (Krishnamurthy et al. 2025) detects unocculted spots at
   5.2 sigma (f_spot 4.7%, spots 980 K cooler than a 4410 K photosphere, the spot temperature at their prior edge) and
   says ignoring them overestimates water by about 40x. Other WASP-107b JWST analyses (NIRCam+MIRI, Welbanks et al.
   2024; NIRSpec G395H, Sing et al. 2024) fit no stellar term. Our WASP-107b data: NIRISS SOSS order 1 from 1.02 um,
   NIRCam F322W2 and F444W, MIRI LRS. We computed the spot signal that a per-group grey offset cannot absorb, on our
   own bins, with BT-Settl PHOENIX spectra: at the published spot parameters the leftover chi-square is 125 over 318
   bins (NIRISS 46, NIRCam F322W2 77, F444W 1, MIRI 2; max 1.6 sigma in a single bin); with 2% coverage and 500 K
   cooler spots it is 10; with 4% and 500 K, 41.
   Proposed handling: the WASP-107b headline fit follows the uniform no-spot rule; a second, flagged fit adds one
   shared spot set (covering fraction, spot temperature, photosphere temperature), and both are reported.
   Question: is that defensible, or should the rule be "add one shared spot set wherever a published JWST analysis of
   the same host reports unocculted spots at >3 sigma" (which would put spots in WASP-107b's headline fit)? Which
   would a referee prefer, and why?

2. H- bound-free continuum (free constant number fraction, log10 X in [-14.6, 0], as in Louie et al. 2025 for
   WASP-17b). Decision: fit it only where data reach blueward of 1.64 um AND Teq >= 1500 K. Evidence: a Saha estimate
   (H2 = 2H, Na and K thermal ionization, solar to 100x solar, 1 mbar to 0.1 bar, no condensation) gives equilibrium
   log10 X_H- of about -20 at 1000 K, -15 at 1400 K, -14.2 at 1500 K, -12.2 to -11.7 at 1800 K, -11.3 to -10.7 at
   2000 K. In our model, log10 X = -12 changes the depth by ~3 ppm at 1.02-1.2 um, -11 by ~30 ppm. Louie et al.
   retrieved -10.19 on WASP-17b (Teq ~1750 K), above this equilibrium estimate. Alternative: fit H- on every planet
   with blue data (simpler rule, but a free continuum on cool planets that has no physical source and can trade with
   the cloud). Which is better, and is 1500 K a sensible threshold?

3. C/O prior: uniform in C/O (not log-uniform) between 0.025 and the model's upper limit (~0.7-0.97, set by the
   chemistry parametrization). Published equilibrium retrievals use uniform C/O up to 1.5-2; photochemical grids
   0.6-0.75. Any objection to the shape or the lower edge?

4. Infrared opacity of the Guillot (2010) T-P profile: log10 kappa_IR uniform in [-4, 1] (cm^2/g). Published ranges
   run from [-4, 0] to [-3, 2]. Profiles leaving the 120-3380 K opacity-table window are rejected, which empties the
   top of a wider range. Fine?

For each item: agree or disagree, the strongest referee objection, and what you would do. Cite papers only if you are
confident they exist (first author, year, journal or arXiv id), and mark any you are unsure of. Be brief.
