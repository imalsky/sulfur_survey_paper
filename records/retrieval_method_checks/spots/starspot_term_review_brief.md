You are an independent expert on exoplanet transmission spectroscopy and atmospheric retrievals. Read-only: change no file. Answer one design question for a JWST population study. Check the literature claims you make; say "from memory" where you did not check.

## The study
- 15 transiting giant planets (Teq about 700-1650 K, hosts 4400-6500 K), one uniform retrieval per planet: photochemical kinetics (VULCAN) inside a nested sampler, to measure S/O, O/H, C/O and Kzz. The sulfur signal is SO2 at 4.0-4.1 um (and 7-9 um), H2S at 3.8-4.5 um.
- Data per planet: always one 3-5 um mode (NIRSpec G395H/G395M, PRISM, or NIRCam F322W2+F444W). Six planets also have NIRISS SOSS (0.6-2.8 um), three have MIRI LRS (5-10 um).
- The model has: a free constant offset per instrument group (integrated out), a power-law haze slope plus grey/Mie cloud, no noise inflation, 12-17 free parameters. Each run costs about 40 GPU-hours; the cost grows with the number of parameters.
- Current rule on stellar contamination (transit light source effect, unocculted spots/faculae): the model has NO stellar term. A planet is dropped from the sample when its own JWST paper prefers unocculted spots at about 3 sigma or more (WASP-107b, WASP-52b, HAT-P-18b were dropped this way). 8 of the 15 remaining papers never tested for spots. A residual estimate with PHOENIX spectra at the Rackham et al. 2019 mean spot coverage gives a small leftover after the free offsets for all planets but HD 189733b.
- Files to read (absolute paths): /home/imalsky/VULCAN_Project/sulfur_survey_paper/methods.md (sections "The 15 planets", "Cuts", "Starspots", the model and priors table); /home/imalsky/VULCAN_Project/sulfur_survey_paper/extensive_methods.md (section "Starspots" with the per-planet literature and the residual estimate); /home/imalsky/VULCAN_Project/sulfur_survey_paper/records/retrieval_method_checks/spots/starspots/ (tls_residual.py, tls_residual.csv, results.csv, added_planets_literature.md).

## The question
The maintainer now asks: would it be better to ALLOW for starspots, as one additional free parameter fitted for every planet (the same rule for all 15), instead of fitting none and dropping the spotted planets?

Please answer:
1. What does the field do? (a) JWST population/survey papers; (b) single-planet JWST papers with and without optical coverage. Name papers and the parameterisation each uses (number of free parameters, priors, spot temperature treatment, faculae or not, stellar model grid).
2. Is ONE parameter a defensible parameterisation? If yes, which one, with what fixed (for example spot covering fraction free, spot temperature fixed by a published Teff relation), and with what prior? If one is not enough, what is the smallest defensible set?
3. For a planet with only 2.8-5.2 um data and a free offset per detector, is the term constrained at all, or prior-dominated? What happens to S/O, the haze slope and the offsets: degeneracies, bias, and wider or narrower posteriors? For planets with SOSS or PRISM, is it constrained?
4. Does a fitted term make it defensible to bring back the planets dropped for spots (WASP-107b, WASP-52b, HAT-P-18b), or to keep HD 189733b more safely?
5. Risks: degeneracy with H2O bands and the haze slope, stellar model error (PHOENIX against real spots), spots that differ between visits taken at different epochs (each instrument is a different epoch here), the interplay with the free per-instrument offsets.
6. Your recommendation, one of: (A) keep the current rule (no term, drop spotted planets); (B) one fitted parameter for every planet; (C) a fuller fitted term for every planet; (D) no term in the main fit, plus a with/without sensitivity run reported for each planet; (E) something else. Give the reason, the exact parameterisation and priors if you recommend a term, and the test that would show the choice is safe (for example an injection-recovery).

Form: under 700 words, plain sentences, numbered as above. State your confidence in each answer.
