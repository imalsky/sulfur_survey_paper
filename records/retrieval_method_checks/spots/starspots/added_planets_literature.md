# Unocculted-spot check for the seven added planets

The rule drops a planet if its own JWST analysis prefers unocculted spots or faculae at about 3 sigma or more on
the data the survey fits. An occulted spot crossing does not trigger the rule. The rows are in
`added_planets_literature.csv`. Checked 14 Dec 2026.

**Result: no planet is dropped.**

- **WASP-80b:** the only one with a JWST paper that tested unocculted spots on the fitted visits. That paper found
  no preference.
- **WASP-69b:** tested only on its NIRISS SOSS visit, which the survey does not reduce. Contamination was
  disfavoured there.
- **The other five:** no test on the fitted data.

Labels: [read] the passage was read; [inferred] reasoning, not a passage; [figure] read off a figure, with no
number in the text. Page numbers are PDF pages.

## How the search was done

- Papers: arXiv 2604.13168, 2608.19756, 2608.28538, 2609.00263, 2507.15854, 2611.08676 and 2309.04042.
- The text was searched twice: as laid out, and with line breaks joined, which catches words split across lines.
  Search stems: spot, facul, contam, hetero, inhomog, unocc, TLS, Rackham, activ, crossing.
- arXiv API searches, newest first: title or abstract for each planet name; all fields for each name with and
  without a space before "b", and "Grand Tour"; authors Fu, Cubillos, Gascon, S. P. Schmidt, McCreery.
- Limit: the arXiv search splits hyphenated names and loses hits (the "WASP-80" query did not return Bell et al.
  2023). So each "no paper" result also rests on `records/planet_selection/literature_status.md`, and on later papers
  that call the data "in prep".

## WASP-80b

1. Papers
   - Bell et al. 2023, arXiv 2309.04042: F322W2 transit and eclipse. [read]
   - Triantafillides et al. 2026, arXiv 2604.13168 v3, "The Identification of CS2 and Evidence for Carbon-Sulfur
     Chemical Coupling in a Warm Giant Exoplanet Atmosphere". It fits F322W2 and F444W (the fitted visits) jointly
     with MIRI LRS. [read] Its p.3 date "24 September 2023" is a typo: the methods give the MIRI date as "UT 2022
     September 24". [read]
   - Not on fitted data: Fu et al. 2025 (2507.15854) gives SOSS limb spectra; Sing et al. 2026 (2609.00263) fits
     only the SOSS white light curve. [read]
2. Test for unocculted spots
   - Bell et al. 2023: no. [read; the joined-text sweep has no stellar-contamination hit] Free retrieval, Methods
     p.10: "a total of 17 parameters: 6 for the volume mixing ratios ..., 6 for the pressure-temperature profile,
     4 for the inhomogeneous clouds and hazes, and 1 for the reference pressure". Grid fit, p.12: "a total of 6
     parameters to fit the transmission spectrum".
   - Triantafillides et al. 2026: yes, as a trial in the grid retrieval of the joint spectrum. [read] Section 5,
     p.18: "We also experimented with power-law hazes and stellar heterogeneity, but these had virtually no impact
     on the nominal solutions, unsurprising as our data cover relatively long (> 2.5µm) wavelengths where these
     effects are minimal." Table 2, p.19: fspot = 0.01 +0.01/-0.01 (prior 0 to 0.5); Tspot = 3746 +271/-620 K.
3. Preference
   - None is stated: no Bayes factor or sigma for the spot term. [read] fspot is within about 1 sigma of zero.
     [inferred from Table 2]
   - The text says "for a total of 8 free parameters"; Table 2 lists ten. The eight non-spot rows match the text's
     list, so the nominal fit probably has no spot term, and fspot and Tspot come from the trial run. [inferred]
4. Occulted spots
   - Bell et al. 2023, F322W2 transit (1185/2), Methods p.8: "There is no evidence for stellar activity in either
     observation nor any starspot crossings in the transit observations". The only cuts are >10-sigma outliers,
     plus the first 110 integrations of the eclipse. There is no spot mask. [read]
   - Triantafillides et al. 2026, Section 3.5, p.12: "The NIRCam/F444W and simultaneous shortwave (F210M)
     observations show the signature of an occulted star-spot just before egress. Additionally, the MIRI/LRS
     broadband lightcurve also shows the signature of occulted star-spots just before egress. In the broadband
     joint transit model, we mask the occulted starspots in these lightcurves. However, for the NIRCam spectral
     lightcurves we fit a Gaussian shape to the signal of the occulted spots". The spot centre time and width were
     fitted to F210M, but no values are quoted, and the text gives no masked time window. [read]
   - Fig. 5 (p.20): the F210M bump spans about +0.01 to +0.03, peaking near +0.02, on an axis labelled "Phase".
     [figure] The axis is probably days from mid-transit: in Fig. 1 egress is near +0.04 d, and in Fig. 5 the flux
     is still in transit at +0.03. [inferred]
   - Spectroscopic fits: Eureka! fits F444W with a 3-spot fleck model (Section 3.7.2, p.14). MIRI: "three occulted
     starspots were favored" (Section 3.8.1, p.16). The F322W2 visit is not named as spotted; its Eureka! fit is a
     plain batman model (p.14). [read] Fig. 6: the F444W spot heights in the spectroscopic light curves are about
     100 to 1000 ppm. [figure]
   - Fu et al. 2025, Fig. 3 caption, p.5: "The spot crossings are removed from the light curves". This is the SOSS
     visit, and the caption does not say which of its nine planets have crossings. [read]
5. Host
   - Bell et al. 2023: "cool K7–M0 V star" (p.2); "the star has previously been estimated to have a ∼3%
     spot-covering fraction" (p.8). [read]
   - Triantafillides et al. 2026: Teff = 4143 K (p.13); TESS rotation period 3.15 ± 0.01 d, "a roughly sinusoidal
     signal ... consistent with starspot-induced modulation" (Section 4.1, p.17); Lx = 8.0e28 erg/s, in the
     saturated regime; age < 195 Myr. log R'HK is cited with no value printed. [read] TESS modulation is about 0.3
     to 0.4 % peak to peak in Fig. 7. [figure]
6. Verdict: keep (tested, no preference). Flag: the host is young and spotted. The fitted F444W visit has an
   occulted spot, which the paper fits out. The fitted F322W2 visit has none.

## WASP-69b

1. Papers: no JWST paper analyses the fitted G395H visit (3712/1). [read] Wang et al. 2026 (2608.19756) analyses
   the SOSS visit 5924/2. [read] Schlawin et al. 2024 (2406.15543) is emission [title read]; 2601.02621, 2611.34720
   and 2608.11881 use WASP-69b only as a model case [abstracts read].
2. Test: none on the fitted data. On SOSS, Wang et al. Section 5.2, p.10: "In retrievals that considered impacts
   on the transmission spectra from the transit light source effect (TLSE ...), we marginalized over possible
   stellar contamination from unocculted starspots or faculae". The fhet prior is U(0, 0.5) (Table 4). [read]
3. Preference (SOSS only, each limb separately): Section 5.3.2, p.14: "the models without stellar contamination
   are favored by ∆BIC = 10.3 and 8.2 for the evening and morning limbs". The same passage: "the inferred spot
   covering fractions are 0.12±0.02 and 0.03±0.02 for the evening and morning spectra ..., differing by more than
   3σ". [read] That ">3σ" is the gap between the two limbs, not a preference for spots. Flag: the evening-limb
   fraction is about 6 sigma from zero [inferred], inside a model that delta BIC disfavours, and on SOSS only, so
   it does not trigger the rule. No limb-combined spectrum was tested. [inferred] Delta BIC was not converted to
   sigma.
4. Occulted spots: Wang et al. report none. A "facular crossing" appears only as a citation of the ground-based
   work of Petit dit de la Roche et al. 2024 (Section 7.1). [read]
5. Host (Wang et al.): "an active K dwarf" (p.2); Teff = 4920 +60/-40 K (Table 2). No log R'HK and no rotation
   amplitude are given. [read]
6. Verdict: keep (untested on the fitted G395H). The one JWST test, on SOSS, disfavours contamination.

## HAT-P-1b

1. Papers: Ashtari et al. 2026, arXiv 2608.28538: G395H (5924/8) fitted jointly with HST STIS and WFC3. [read] No
   paper on SOSS 1201/3 or MIRI 2950/1. [read, `literature_status.md`]
2. Test: no. In the joined text the stems hit only "heterogeneous, cross-generational results" (about the
   literature) and "inhomogeneous cloud and haze". Table B1 (p.21) lists every POSEIDON and SANSAR prior; none is
   stellar. [read]
3. Preference: none.
4. Occulted spots: none reported. [read]
5. Host: "one of the stars of a binary pair of G-stars" (p.2); Teff = 5980 K, adopted for limb darkening. No
   activity index is given. [read]
6. Verdict: keep (untested).

## WASP-131b, WASP-63b, HATS-72b

No JWST paper was found for any of the three, so there is nothing to test. Verdict for each: keep (untested).

- WASP-131b: the arXiv hits are 2304.12163, 2001.08225 and 2001.08224, none from JWST. [titles read] Teff = 5990 K
  (`records/planet_parameters/reduction_params.csv`), about F9/G0. [inferred]
- WASP-63b: the only arXiv hit is Maciejewski et al. 2023 (2312.03319), a TESS paper. [title read] Teff = 5550 K,
  about G7. [inferred]
- HATS-72b: the only arXiv hit is Coria et al. 2026 (2611.08676), on host-star abundances. [abstract read] Teff =
  4656 K, about K4. [inferred]

## WASP-6b

1. Papers: no JWST spectrum paper. Sing et al. 2026 (2609.00263) fits the PRISM 5924/16 white light curve, for
   limb darkening only. [read] The spectrum is "Fu et al. 2026, in prep." [read, `literature_status.md`]
2. Test: none. Sing et al. 2026 has no spot, crossing or contamination hit. [read]
3. Preference: none.
4. Occulted spots: none reported in Sing et al. 2026. [read] Tregloan-Reed et al. 2015 (1503.09184) is titled
   "Transits and starspots in the WASP-6 planetary system", so ground-based crossings are known. [title read]
5. Host: Sing et al. 2026, Section 3, p.11: "WASP-6, which has a log[R'HK] = −4.741 (Sing et al. 2016; see Table
   2) making it the most active star in the current study where the classical activity measurement is defined".
   [read] Teff = 5438 K, about G8/G9. [inferred]
6. Verdict: keep (untested). Flag: the host is active, and crossings have been seen from the ground.
