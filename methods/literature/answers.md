# Literature answers for the survey decisions (Q1, Q3, Q5, Q7, Q9)

Labels: [V] = verified, I read the primary text this session (PDF from arXiv, converted to text, in `pdf/`).
[I] = inferred or from a search snippet / fetched summary, not read in the primary text.
Quotes are verbatim from the text. Papers are named with their arXiv ID. The files are in
`/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/literature/pdf/`.
POSEIDON source read from GitHub main (`POSEIDON/core.py`), saved in `src/`.

---------------------------------------------------------------------------------------------------

## Q1. Mie silicate material for the five MIRI LRS planets

### What each paper says [V]

| Planet | Paper | Material reported |
|---|---|---|
| WASP-17b | Grant+ 2023, 2310.08637 | SiO2 (quartz), crystalline alpha-quartz |
| HD 209458b | Chubb+ 2026, 2606.00177 | Mg silicates: Mg2SiO4 or Mg2SiO4 + MgSiO3, not SiO2 |
| WASP-107b | Dyrek+ 2024, 2311.12515 | Silicate, material not fixed: SiO, SiO2, MgSiO3 all fit |
| WASP-39b | Powell+ 2024, 2407.07965 | No condensate feature detected |
| HAT-P-12b | Heinke+ 2026, 2604.01219 | No silicate feature (one line, see below) |

- WASP-17b. "We find that SiO2 (s) is favoured as the dominant cloud species, and is statistically preferred over
  no clouds by 3.5σ in our POSEIDON free retrievals and at 4.2σ in our PICASO equilibrium-chemistry forward models."
  They also tried MgSiO3 and Mg2SiO4: "But, these cloud species could not match the observed mid-infrared
  spectroscopic features." Amorphous SiO2 fits worse (reduced chi2 0.98 to 1.05).
- HD 209458b. Abstract: "The observations indicate the presence of magnesium silicates, most likely Mg2SiO4 or a
  mixture of Mg2SiO4 and MgSiO3." Section 4: "we do not significantly prefer Mg2SiO4 (i.e., forsterite) over
  amorphous MgSiO3 (i.e., enstatite) (Δln(Z)=1.4) when considering the LRS spectra only." SiO2 mixes are not
  preferred (Table 3). Crystalline vs amorphous cannot be separated at the given S/N.
- WASP-107b. "all setups including any silicate component (either SiO, SiO2 or MgSiO3) are preferred over
  simplified setups." Their ARCiS fit uses a mixture: "amorphous MgSiO3, SiO2, SiO and amorphous carbon". Silicates
  are favoured at about 7 sigma. So the data do not pick one species.
- WASP-39b. The Mie retrieval (PyratBay) "did not detect spectral signatures of any condensates in the data";
  "the assumption of a patchy gray cloud was the most suitable for the quality of the observations." Forward models
  (PICASO + Virga) used Na2S, MnS and MgSiO3 clouds. Calamari+ 2026 (2603.12479) reads Powell as: "Despite the
  inability of Mie-scattering cloud models to detect spectral signatures in the transit data, Powell et al. (2024)
  do require a grey cloud prescription". Later papers (Arfaux & Lavvas 2024; Ma+ 2025, both cited by Calamari+ 2026)
  found Na2S + enstatite (NIR) and quartz + enstatite (MIR) clouds [I, via Calamari+ 2026].
- HAT-P-12b. Heinke+ 2026 has no silicate retrieval. One sentence: "it does not exhibit any strong MIRI-specific
  features (e.g. SO2 and silicate clouds; Dyrek et al. 2024)". They also state: "no attempt was made to characterize
  unocculted stellar heterogeneities."
- Dubey+ 2026 (2611.26548) does NOT use one silicate for all planets. "Most planets used a gray cloud deck";
  "WASP-17 b was treated separately with the Ackerman and Marley [66] cloud model and crystalline SiO2 Mie
  scattering, following Louie et al. [67]." SiO2 prior: log-uniform mass fraction [1e-11, 1e0], particle radius
  fixed at 0.06 um, cloud-base pressure 1e-6 to 1e3 bar. They say the SiO2 treatment is "used to avoid forcing a
  gray or power-law cloud description onto a planet for which dedicated analyses have already reported condensate
  cloud opacity."

### Is there a published basis for one material for all planets? [V]

No paper I found does a homogeneous multi-planet MIRI silicate analysis with one fixed material. The only published
rule that picks the material from a system property is the Mg/Si rule:

- Calamari+ 2024 (2401.11038), abstract (so MgSiO3 is the only material common to both branches): "atmospheres with bulk Mg/Si ≲ 0.9 will form enstatite (MgSiO3) and quartz
  (SiO2) clouds and atmospheres with bulk Mg/Si ≳ 0.9 will form enstatite and forsterite (Mg2SiO4) clouds." In the
  text: "If Mg/Si = 1, no forsterite condenses and the only oxygen-rich condensate is enstatite."
- Calamari+ 2026 (2603.12479): "current silicate cloud species determinations of WASP-17 b, WASP-107 b, WASP-39 b
  and HD 189733 b are in line with predictions laid out in Calamari et al. (2024) based on each system's host star
  Mg/Si ratio". Host Mg/Si in their Table 1: WASP-17 0.90±0.03, HD 189733 0.90±0.03, WASP-39 1.05±0.03,
  WASP-107 1.08±0.18.
- Chubb+ 2026 applies it to HD 209458 (Mg/Si ~ 1): "we would not expect SiO2 and Mg2SiO4 together, while SiO2 and
  MgSiO3 are unfavored", and "the two other confirmed cloud detections on hot Jupiters, HD 189733 b ... and WASP-17 b
  ..., orbit stars with Mg/Si < 0.9 and have SiO2 clouds".
- The rule assumes the planet inherits the stellar Mg/Si and that sequestration at depth holds at the terminator
  (Chubb+ 2026 says so). Host Mg/Si for HAT-P-12 was not found in my sources.

Other temperature-based statements [V]:
- Gao+ 2020 as quoted by Grant+: "below 950 K aerosols are dominated by hazes, and above this temperature silicate
  clouds dominate with minor contributions from other oxygen-rich species."
- Parmentier+ 2016 (1602.03088): "We suggest that a transition occurs between silicate and manganese sulfide clouds
  at a temperature near 1600 K". That is silicate vs MnS, not between silicates.
- Grant+ 2023 Eq. 4 (SiO2 condensation curve): 10^4/Tcond(SiO2) ≈ 6.14 − 0.35 log PT − 0.70[Fe/H]. At solar [Fe/H]
  this is about 1390 K at 1 mbar, 1460 K at 10 mbar, 1540 K at 0.1 bar, 1630 K at 1 bar (my arithmetic from the
  equation). Both Mg silicates "have similar condensation profiles" (Chubb+ 2026, Fig. 7), so T alone does not
  separate MgSiO3 from Mg2SiO4. [V for the quotes, my arithmetic for the numbers]
- Moran+ 2024 (2408.00698): "at the high temperatures of brown dwarf and hot Jupiter upper atmospheres, quartz is not
  the stable crystalline form of silica ... both α- and β-quartz form below 1143 K at 1 bar". So crystalline SiO2
  above that is tridymite/cristobalite, not quartz. This matters if one picks "quartz" refractive indices.

### Options and recommendation

1. One fixed material for all (e.g. SiO2 as in Dubey for WASP-17b, or amorphous Mg2SiO4). Simple, but no paper does
   it for a sample, and it contradicts the per-planet fits (Grant: Mg silicates fail on WASP-17b; Chubb: SiO2 not
   preferred on HD 209458b).
2. Rule by host Mg/Si (Calamari 2024/2026): SiO2 + MgSiO3 if Mg/Si ≲ 0.9, MgSiO3 + Mg2SiO4 if ≳ 0.9. One rule for all
   planets, published, and it reproduces 4 of 4 tested planets (WASP-17b, HD 189733b, WASP-39b, WASP-107b) per
   Calamari 2026, plus HD 209458b per Chubb 2026. Weak point: WASP-17b and HD 189733b sit at 0.90, right on the edge.
3. Nested mixture: Mg2SiO4 (or MgSiO3) base, with a free fraction of a second species that collapses to zero. Precedent:
   Chubb+ 2026 "MgSiO3 fraction" = MgSiO3 / (MgSiO3 + Mg2SiO4) and the Dyrek+ mixture.
4. Generic opacity (gray/power-law) on planets whose MIRI data show no feature (WASP-39b, HAT-P-12b): precedent is
   Powell and Dubey.

Strongest precedent for "one rule": option 2 (Calamari+ 2024, applied in Calamari+ 2026 and Chubb+ 2026). Strongest
precedent for "extra freedom only where data can constrain it": option 3 or 4 (Dubey: SiO2 only on the one planet
with a dedicated detection; Powell: no Mie detection on WASP-39b).

---------------------------------------------------------------------------------------------------

## Q3. Unocculted spots across visits

### Formula [V]

Rackham+ 2018 (1711.05691), Eq. 1 (one heterogeneity):

    D_λ,obs = D_λ / [ 1 − f_het ( 1 − F_λ,het / F_λ,phot ) ]

with D the nominal transit depth, f_het the fraction of the projected stellar disk covered, F the spectra of the
heterogeneity and of the photosphere. With spots and faculae:

    ε_λ,s+f = 1 / [ 1 − f_spot (1 − F_λ,spot/F_λ,phot) − f_fac (1 − F_λ,fac/F_λ,phot) ]

Pinhas+ 2018 (1808.10017), Eq. 9 has the same form (S_u over S_o, with δ for the covering fraction). The same
"contamination factor" appears as Eq. 16 in Rathcke+ 2021 (2104.10688).

### Priors [V]

| Source | Covering fraction | Heterogeneity T | Photosphere T | Grid |
|---|---|---|---|---|
| Pinhas+ 2018, Table 1 | δ uniform 0–0.5 | Thet uniform 0.5 Tphot – 1.2 Tphot | Gaussian, planet specific (their Table 2) | PHOENIX (Husser 2013), DRIFT-PHOENIX below ~2300 K |
| POSEIDON defaults (`core.py`) | f_het, f_spot, f_fac: [0, 0.5] | T_het [0.6, 1.2] Tphot; T_spot [0.6, 1] Tphot; T_fac [1, 1.2] Tphot; log g_het ± 0.5 around photosphere | Gaussian, T_eff_error default 100 K, log g error 0.1 | pysynphot (`cbk04` or `phoenix`) or PyMSG (Goettingen-HiRes) |
| Rackham & de Wit 2024 (2303.15418), Table 2 | filling factors: joint Dirichlet, sum to 1, ordered f1>f2>f3>f4 | component T uniform 2300–5500 K | not separate; all component T uniform | PHOENIX, MPS-ATLAS, SPHINX |
| Rackham+ 2023 (SAG21 review, 2201.09905) | no priors of its own | – | "Some studies ascribe Gaussian priors to T*,phot (e.g., Pinhas et al. 2018; Rathcke et al. 2021) ..., while others use uniform priors (e.g., Iyer & Line 2020)" | "Many model stellar grids are available" |
| Rackham+ 2018 / 2019 (forward models) | from variability: for a 1% I-band amplitude, M-dwarf f_spot_mean about 0.01 (giant spots) or 0.09–0.20 (solar-like spots), max up to 0.5 (their Table 3) | Tspot = 0.86 Tphot (M); Tspot = 0.418 Tphot + 1620 K (FGK); Tfac = Tphot + 100 K | Teff from spectral type | PHOENIX (+ DRIFT-PHOENIX for M5–M9) |
| Rathcke+ 2021 (WASP-79b) | f_het uniform 0–0.5 | not read in detail | Gaussian, 100 K (POSEIDON, ATMO), 500 K (NEMESIS) | Castelli-Kurucz 2004 via pysynphot |
| Kepler-12b (2611.41912) | uniform 0–1 | uniform 6100 ± 2000 K | normal 6100 ± 100 K | not stated in the lines read |
| TRAPPIST-1c (2409.19333) | uniform 0–50% each for spots and faculae | ΔT: spots ≥100 K and ≤1000 K cooler, faculae 0–1000 K hotter | Gaussian 2566 ± 50 K | PHOENIX via PyMSG (also SPHINX) |
| KELT-7b (Schmidt+ 2026, 2607.06708) | f_het U(0, 0.5) | T_het U(4738, 8122) K | N(6632, 60²) K | PHOENIX via PyMSG |

Common choices: 3 parameters (f_het, T_het, T_phot), fixed log g = photosphere log g, PHOENIX (Husser+ 2013) as the
grid. Fournier-Tondreau+ 2024 (2310.14950) say "the most common being a three-parameter model that fits for the
temperature and covering fraction of a single heterogeneity (Pinhas et al. 2018)" and add free log g_het and two
populations. Their POSEIDON priors: f_het U[0, 0.5], T_het U[3500, 1.2 T*], T_phot Gaussian (σ 80 K).

### One covering fraction per visit or shared? [V unless marked]

There is no consensus. The evidence splits by how far apart the visits are and whether the retrieval is
multi-instrument:

Shared across visits / instruments:
- Kepler-12b (2611.41912, two visits "separated by approximately two months"): the baseline is one static
  heterogeneity for both visits. Letting T_het and f vary per visit was tested: "allowing for temporal changes in
  unocculted stellar heterogeneities yields a more modest increase in evidence (ln B = 2.2 − 3.3)", smaller than for
  varying cloud fraction (ln B = 6.5). Heterogeneities in the base fit were not favoured (ln B = −1.6).
- WASP-79b (Rathcke+ 2021): one set (f_het, T_het, T_phot) fitted to the whole near-UV to IR spectrum (STIS, WFC3,
  Spitzer, ground; epochs differ) [I: abstract says "from the full near-UV to infrared transmission spectrum ...
  using three independent retrieval codes"; the sentence "We adopt a consistent prescription for stellar heterogeneity
  across all three codes" is about the codes, not about visits].
- KELT-7b (Schmidt+ 2026): one f_het, T_het, T_phot for NIRISS + NIRSpec + WFC3/UVIS, plus three free offsets
  U(−750, 750) ppm between data sets. They note the inferred 25% faculae "is likely unphysical".
- HATS-6b (2608.16990): two PRISM transits fitted as a co-added spectrum with a single spot fraction and
  temperature (PHOENIX via PyMSG) [I: from the methods lines read; spot parameters of the co-added fit]. They find
  "HATS-6 b is not as deeply affected by the TLS".

Separate per visit:
- TRAPPIST-1c (Radica+ 2025, 2409.19333): "We perform independent fits to the spectrum of each visit, as they are
  separated by about one year and should not, a priori, be affected by the same TLS contribution." The retrieved
  parameters were consistent: "Despite being separated by 367 days, the retrieved spot and faculae..." (abstract).
- TOI-5205b (GEMS, 2502.06966): three visits fitted individually and as a co-added spectrum; "slight differences in
  the TLS contamination ... intrinsic to each visit propagate through the planet reference radius and cloud-top
  pressure covariances".
- TRAPPIST-1c four-transit framework (2609.37722): "a Gaussian process per epoch modelling the time-varying stellar
  contamination and a single atmospheric model shared across epochs."
- TRAPPIST-1 e (Espinoza+ 2025) is the same GP-per-epoch approach (as quoted in 2609.37722) [I].

Do not combine at all:
- WASP-52b (MEP, 2609.21810): "the combined NIRISS/SOSS and NIRSpec/G395H spectrum shows the stellar contamination
  slope varies across different epochs ... standard atmospheric+stellar retrieval approaches are not suitable for the
  combined JWST NIRISS/SOSS + NIRSpec/G395H dataset. We verified this by attempting a combined retrieval ..., which
  resulted in an unphysically high H2O abundance (≳ 10%)." The NIRISS paper (2412.17072) fitted spots + faculae on
  one visit: f_spot ≈ 30 ± 10%, f_fac ≈ 20 ± 10%, 3.6 sigma.

Single JWST visit (no multi-visit precedent):
- HAT-P-18b (Fournier-Tondreau+ 2024): the JWST retrieval uses the one NIRISS visit; HST/WFC3 and Spitzer were
  compared separately. Unocculted spots 5.8 sigma; preferred solution f_spot = 12 +5/−3 %, f_fac > 4 % (2σ lower limit), T_spot = 4045 K, T_fac about 4950 K.
- WASP-107b (Krishnamurthy+, 2505.20588, the 2025 arXiv paper; I found no 2026 version): spots only in the NIRISS
  SOSS retrieval (5.2 sigma, SCARLET); "stellar contamination is not considered in the NIRSpec/G395H retrievals".
  Murphy+ 2025 (2505.13602) says the effects "should be considered when combining multiple instruments or visits".
- GJ 1214b (Porqueras-León+ 2026, 2609.35721): not a retrieval; correction from contemporaneous monitoring; the JWST
  visit was at "a favourable rotation phase with low stellar contamination".
- HAT-P-12b (Heinke+ 2026): no unocculted-spot model.

Strength of the precedents: the three shared-set cases are weak. Kepler-12b found no evidence for heterogeneities
(ln B = −1.6); Schmidt+ call their 25% faculae "likely unphysical"; WASP-79b did not test per-visit freedom. The only
paper that gives a reason for the choice (TRAPPIST-1c) fits per visit, and WASP-52b shows a combined fit failing.

Reading for the survey: for visits months to years apart, the literature either fits one set with data offsets
(Kepler-12b, WASP-79b, KELT-7b) or avoids combining (WASP-52b) or fits per visit (TRAPPIST-1c, a high-contamination
M dwarf). A per-visit f_het is only precedented where contamination is strong and the visits are about a year apart.
For giant planets around quiet FGK stars, one shared set with per-instrument offsets has the most precedent
(Rathcke, Kepler-12b, Schmidt). A nested option that collapses to the shared case: shared f_het as base, per-visit
f_het added only for stars with a detection (WASP-52 is the cautionary case).

---------------------------------------------------------------------------------------------------

## Q5. H- opacity

### Which papers include H-, and how n_e is obtained [V]

| Paper (planet, Teq) | H- included? | How |
|---|---|---|
| Louie+ 2025 (2412.03675), WASP-17b, Teq 1755 K, NIRISS SOSS + HST + Spitzer + MIRI | Yes, detected | POSEIDON "H− bound-free absorption (for models with H− included, John 1988)"; H- is a free constant-in-altitude mixing ratio. log H- = −10.19 +0.30/−0.23. "a nested Bayesian model comparison using Model B with and without H− favors its inclusion at 5.1σ". Free-free is not included. Also pRT retrieval consistent. vs gray cloud: 3.1σ. With SOSS alone, H- vs no H-: 4σ (POSEIDON) and 3.3σ (pRT) |
| Schmidt+ 2026 (2607.06708), KELT-7b, Teq 2025 K, NIRISS + NIRSpec + UVIS | Included, NOT detected | "In our free retrievals we include H− bound-free absorption using the line list from John (1988)". Free VMR: log X_H- = −10.11 +1.20/−1.16, "within an order of magnitude of the equilibrium value". Abstract: "but not H− or clouds". The equilibrium-chemistry runs: H- in the grid chemistry |
| Ahrer+ 2025 (2509.12479), KELT-7b G395H | not retrieved (mentioned as "unknown H- opacity") | cloud-deck discussion only |
| Mukherjee+ (2505.10910), WASP-94Ab | No | opacity list: CO, CO2, CH4, H2O, SO2, H2S, HCN, NH3, K, OCS + CIA + Rayleigh |
| Radica+ 2023 (2305.17001), Taylor+ 2023 (2305.16887), Radica+ 2026 (2604.05049), Wang+ 2026 panchromatic (2511.16771), WASP-96b, Teq about 1300 K [I] | No (no mention in the text, searched "H−", "bound-free", "hydrogen anion", "John") | blue slope fit with scattering aerosols |
| Claringbold+ 2026 (2601.13104), HAT-P-30b (BOWIE-ALIGN) | No mention | – |
| Fournier-Tondreau+ 2024, HAT-P-18b | No | – |
| Rathcke+ 2021 (2104.10688), WASP-79b, HST | Yes, 3.3σ | "treat the mixing ratios of H−, H, and e− as independent free parameters"; includes bound-free and free-free (κ = n_H- σ_bf + n_H n_e α_ff). log X_H- ≈ −8.0 ± 0.7 |
| Lewis+ 2020 (2010.08551), HAT-P-41b, 1940 K | Yes, 2.6–2.9σ (jitter 5.1σ for "H-, CrH, AlO or VO") | free; log(H−) = −8.65 ± 0.62. "Under equilibrium thermochemistry, H− is not expected to exist in appreciable (≥10−9 mole fraction) quantities for T ≲ 2500 K (Kitzmann et al. 2018)." Photochemistry (Lavvas+ 2014): electron densities "roughly an order of magnitude higher than predictions from thermal ionization only" |
| Welbanks+ 2022 (2212.03872) | tests HAT-P-41b | the H- claim depends on a few data points (leave-one-out) |
| Alderson+ 2022 (2203.02434), WASP-17b HST+Spitzer | Yes, "H− (John 1988)" in the model | H- free; statistically comparable to the model without |
| Lothringer+ 2025 (2503.15472), WASP-178b, Teq 2470 K, pRT | Yes | "H− (Gray 1992), which is calculated in chemical equilibrium in all cases" (n_e from the equilibrium chemistry) |
| Dubey+ 2026 (2611.26548), 20 planets | Only WASP-121b and WASP-17b | "bulk composition includes atomic H (2%), molecular H2 (74%), and He (4%), along with free electrons represented by a fixed mass fraction of 10−10"; H- bound-free; H- prior log-uniform [1e-14.6, 1e0.4] "motivated from Louie et al." |

Notes:
- Electron density: no read paper computes n_e from Saha ionization of Na and K. The cases are (a) a free H- abundance
  (POSEIDON), (b) free H-, H, e- (Rathcke), (c) full equilibrium chemistry (pRT, Lothringer), (d) fixed e- fraction
  (Dubey). Saha for Na and K is [I]: it is the standard route to an equilibrium n_e at 1500–2000 K but I did not find
  a JWST retrieval that does it. Equilibrium H- stays below 1e-9 for T ≲ 2500 K (Lewis 2020 quoting Kitzmann 2018), so
  the e- from alkali ionization or photochemistry sets the answer.
- Two parametrizations of John 1988 exist. POSEIDON (Louie, Schmidt, Dubey via pRT-style mass fractions) takes a free H-
  abundance: bound-free uses n_H- σ_bf (Rathcke Eq. 14 writes both terms). ExoJAX instead takes n_e and n_H, with the
  Saha factor for H- inside the bound-free coefficient, and has no n_H- input. So a published free log X_H- (Louie,
  Dubey) cannot be passed to ExoJAX without a conversion through n_e and n_H.
- Lowest Teq with a reported H- signal: WASP-79b (HST, 3.3σ bound-free) has Teq about 1700 K [I, literature value; the
  paper's text does not state it], slightly below WASP-17b at 1755 K (JWST, 5.1σ nested vs no H-; 3.1σ vs a gray
  cloud; Louie 2025), so WASP-17b is the lowest-T JWST case. HAT-P-41b 1940 K is 2.6–2.9σ and fragile.
  I found no H- claim at Teq ≲ 1500 K; the 1300–1500 K planets I read (WASP-96b, WASP-94Ab) do not fit H-. The
  physical reason given for the low-T cases is non-equilibrium (photochemistry, H2 dissociative attachment).
  Louie also notes that a sigmoid cloud (Constantinou & Madhusudhan 2024) can mimic the H- shape; they check with
  updated SiO2 indices that "log H− ∼ −10 is still needed".

### Na2S and KCl condensation [V]

- Visscher+ 2006 (astro-ph/0511136), Eq. 28: 10^4/Tcond(Na2S) ≈ 10.05 − 0.72 (log PT + [Na/H] + 0.5[S/H]) ≈ 10.05
  − 0.72 log PT − 1.08[M/H]. They say: "The L dwarf and the Pegasi planet HD209458b are too warm for Na2S
  condensation (assuming [M/H] ≈ 0 ...) and Na remains in the gas." Visscher 2006 has no KCl.
- Morley+ 2012 (1206.4313), Eq. 20: 10^4/Tcond(KCl) ≈ 12.479 − 0.879 log pt − 0.879[Fe/H], "yielding a
  condensation temperature near ∼ 800 K at 1 bar in a solar-metallicity gas". Na2S: they use Visscher's curve.
- My arithmetic from those equations (solar [M/H] = 0, [Na/H] = [S/H] = [M/H]):

| P (bar) | Na2S Tcond, solar | KCl Tcond, solar | Na2S, 100x | KCl, 100x |
|---|---|---|---|---|
| 1e-3 | 819 K | 662 K | 995 K | 749 K |
| 1e-2 | 870 K | 702 K | 1072 K | 801 K |
| 1e-1 | 929 K | 749 K | 1161 K | 862 K |
| 1 | 995 K | 801 K | 1267 K | 933 K |
| 10 | 1072 K | 862 K | 1395 K | 1016 K |
| 100 | 1161 K | 933 K | 1550 K | 1116 K |

  So for terminator pressures of 1e-3 to 1e-1 bar, Na2S needs T ≲ 820–930 K (solar) and KCl T ≲ 660–750 K. Na and K
  stay in the gas (and can ionize) in the terminator of planets with Teq ≳ 1300–1500 K, unless the night side or the
  deep layer is cold. Chemistry-wise, "Sodium sulfide condensation effectively removes all sodium" below the Na2S
  cloud base (Visscher 2006). Powell+ 2024 includes Na2S, MnS and MgSiO3 in Virga grids for WASP-39b (Teq 1100 K).

### ExoJAX H- (`exojax.database.hminus`, `exojax.opacity.opacont`, `exojax.rt.layeropacity`) [V, installed exojax 2.6.0]

- Reference: John (1988) bound-free and free-free coefficients. Bound-free valid for 0.125 < λ ≤ 1.6419 um
  (photodetachment threshold); free-free in two wavelength ranges (0.1823–0.3645 um and > 0.3645 um). The code note:
  "alpha has a value of 1.439e4 micron-1 K-1, the value stated in John (1988) is wrong".
- `log_hminus_continuum(nu_grid, temperatures, number_density_e, number_density_h)`:
  - `nu_grid`: wavenumber, cm^-1, [Nnu]
  - `temperatures`: K, [Nlayer]
  - `number_density_e`: electron number density, cm^-3, [Nlayer]
  - `number_density_h`: H atom number density, cm^-3, [Nlayer]
  - returns log10 of the absorption coefficient in cm^-1, [Nlayer, Nnu]. Computed as
    (κ_bf + κ_ff) × P_e × n_H, with κ in cm^4 dyne^-1 and P_e = n_e kB T (dyne cm^-2).
- `OpaHminus(nu_grid).logahminus_matrix(temperatures, number_density_e, number_density_h)` wraps it; it takes cm^-3 and K.
- `layer_optical_depth_Hminus(nu_grid, temperature, pressure, dParr, vmre, vmrh, mmw, gravity)`: pressure in bar,
  `vmre` and `vmrh` volume mixing ratios of e- and H atoms (number densities = vmr × P/(kB T)), gravity in cm s^-2.
  Returns dtau [Nlayer, Nnu].
- ExoJAX has no electron-density or Saha routine (grep for "saha" and "electron" found none); n_e and n_H must be
  supplied. The Saha factor for H- is inside the bound-free coefficient, so H- itself is not an input.
- Not used in `vulcan-forward/src` or `vulcan-retrieval/src` (grep for hminus / Hminus: no hits).

---------------------------------------------------------------------------------------------------

## Q7. Guillot (2010) priors in published retrievals [V]

In every paper in the table, κIR and γ (γ = κ_v/κ_IR) are fitted as log10 values; T and α are linear. The pRT docs
example uses a linear `gamma` and `log_kappa_IR` in its built-in model, so pRT itself does not force log γ.

| Source | T (Teq or Tirr) | log10 κIR (cm² g⁻¹) | log10 γ | Tint |
|---|---|---|---|---|
| Line+ 2013 (1304.5561), two visible streams: κIR, γ1, γ2, α, β | – (β = Tirr factor, 0 to 2) | κIR from 1e-4 to 10 (log fit) | γ1, γ2 from 1e-4 to 10 (log fit); α 0–1 | fixed 100 K |
| POSEIDON defaults (`core.py` on GitHub main) | T_equ [400, 3000] K | [-5, 0] | [-4, 1] | T_int [400, 3000] K |
| Lothringer+ 2025 (2503.15472), pRT, WASP-178b, "3TP" | Teq [1000, 4000] K | [-3, 2] | [-2, 2] | not fitted |
| Grübel+ 2026 (2607.19579), pRT, WASP-39b, NIRISS+NIRCam+G395H+MIRI+PRISM | Tequ [100, 2000] K uniform | [-6, 2] log-uniform | [-3, 3] log-uniform | [100, 2000] K uniform |
| Mukherjee+ (2505.10910), PICASO, WASP-94Ab | Teq U(800, 2100) K | U(−2.0, +0.5) | U(−2.0, +0.5) | U(30, 630) K; α U(0, 1) |
| Dubey+ 2026 (2611.26548), pRT | Guillot tested, rejected | – | – | – |

- Dubey+ 2026: "We further investigated two prescriptions for the T–P profile: a simple isothermal model and the
  parametric profile of Guillot [71] ... the isothermal profile provided higher Bayesian evidence for all planets
  and was therefore chosen for the analysis." (20 planets with JWST spectra.)
- pRT docs (read at petitradtrans.readthedocs.io, the `guillot` module page): units are "infrared mean opacity in
  units of cm^2/g", gamma "ratio between the visual and infrared mean opacities", T_int and T_equ in K,
  `redistribution_coefficient` 0.25 for the global average. The retrieval version `guillot_global_ret` takes
  `delta` = κ_ir/g instead of κ_IR and g. The docs examples I fetched use an isothermal T prior (300 + 2000 x K, i.e.
  300–2300 K) and fix the Guillot values (T_int 750, T_equ 600, log_kappa_IR −1, gamma 1) [I: fetched summary].
  The docs give no recommended prior ranges.
- Mollière+ 2019 (1904.11504) and the Nasedkin+ 2024 JOSS note (2309.06755) only name Guillot 2010 as one possible T-P profile
  ("Parametrized, e.g., Guillot (2010)"); they give no ranges for it.
- Possible slip in POSEIDON: the default prior dictionary key is `log_kappa_ir` while the parameter name used in the
  model is `log_kappa_IR` [I: seen in two files, not run]. Check before relying on the default.
- Typical ranges for the survey if copying precedent: T 400–3000 K or Teq-centred; log κIR about −3 to 2 (wider
  −6 to 2 in pRT, −5 to 0 in POSEIDON, tighter −2 to 0.5 in PICASO); log γ −2 to 2 (−4 to 1 POSEIDON; −3 to 3 pRT);
  Tint 100–2000 K or fixed 100 K (Line); the data usually do not constrain Tint (Mukherjee: 334 ± 180 K inside a
  30–630 K prior).

---------------------------------------------------------------------------------------------------

## Q9. GJ 3470b

### Properties [V]

- Planet (Beatty+ 2024, 2406.04450): "a radius of 4.2 R⊕, a mass of 11.2 M⊕, and an equilibrium temperature of
  600 K (Bonfils et al. 2012)". The Bonfils+ 2012 abstract itself says m_p = 14.0 ± 1.8 M⊕ and R_p = 4.2 ± 0.6 R⊕, so
  the 11.2 M⊕ is a later value (Beatty does not say where from; the mass is not fitted in their paper) [V for both texts]. Their own values: Rp = 4.22 ± 0.09 R⊕. About 0.035 MJup, so a sub-Neptune, not a giant
  planet (my conversion).
- Host: M1.5 dwarf (Bonfils+ 2012, 1206.5307 abstract: "M1.5 dwarf"). Teff = 3650 ± 50 K (the Gaussian prior from
  Biddle+ 2014 used by Beatty+). R* = 0.50 ± 0.01 R⊙, M* = 0.44 ± 0.04 M⊙ (Beatty+).
- Calibration: it is NOT in the warm/hot giant regime of the survey (Teq 600 K, 4.2 R⊕). It is in the Dubey+ 2026
  sample of 20 planets.

### JWST data [V]

- Beatty+ 2024: JWST NIRCam only: two transits, GTO 1185, F322W2 + F210M (31 Oct 2022) and F444W (second transit);
  plus two archival HST/WFC3 transits and fifteen Spitzer transits. No MIRI and no NIRSpec in this paper. I found no
  other JWST GJ 3470b spectrum in my searches (inferred from search results only, [I]).
- Detections: "we detect water, methane, sulfur dioxide, and carbon dioxide ..., each with a significance of > 3 σ";
  "the lowest mass – and coldest – exoplanet known to show a substantial sulfur dioxide feature". Metallicity about
  100x solar (grid: 125 ± 40x, C/O 0.35 ± 0.1).

### Public data [partly verified]

- Eureka! control and parameter files: Zenodo doi 10.5281/zenodo.10779291 [V, stated in the paper].
- A table of the NIRCam spectrum: "The full machine-readable version of this table is available online" with the
  ApJL article [V, stated; I did not open the journal page].
- Data hosting in MAST HLSP: not verified. Raw data are GTO 1185 in MAST (exclusive period not checked) [I].
- Dubey+ 2026 used the published spectrum; their Data Availability says the spectra "were obtained from previously
  published observations".

### Stellar contamination [V]

- Beatty+ fit stellar heterogeneity (Iyer & Line 2020 prescription) only in the grid-based retrieval: "Stellar
  heterogeneity also appears to play little role in the shape of the spectrum as the spot-covering fraction pushes
  towards the lower prior bound of zero." The free retrieval (Aurora, Madhusudhan & Seager T-P) has no
  heterogeneity term in the text I read.
- They measured the star's variability: "sinusoidal brightness modulations with an amplitude of 2545 ± 130 ppm at a
  period of P = 21.6239 ± 0.0014 days", about half the earlier value, and conclude "we do not expect the variability
  seen in the GJ 3470 system to affect our results significantly". Benneke+ 2019 estimated at most 20 ppm in WFC3
  and < 10 ppm in F322W2/F444W.
- So the published JWST analysis does not need a heterogeneity model. Two JWST visits are the same instrument
  (NIRCam), one epoch each (the F322W2 and F444W transits are separate visits, [V]).

---------------------------------------------------------------------------------------------------

## Notes on gaps

- Q1: Host Mg/Si of HAT-P-12 not found. No homogeneous multi-planet MIRI silicate study found. Dubey+ is a
  population study but takes SiO2 only for WASP-17b.
- Q3: "Krishnamurthy 2026" is not found; the 2025 arXiv paper (2505.20588) was read. HATS-6b spot details are
  from the methods lines, not from a full read.
- Q5: No multi-planet "Ahrer et al. 2026 BOWIE-ALIGN" paper was found. The KELT-7b NIRISS paper (2607.06708) is by
  Schmidt et al. 2026 (author line read; the text does not mention BOWIE-ALIGN). The BOWIE-ALIGN papers checked are
  Ahrer+ 2025 KELT-7b NIRSpec (2509.12479) and Claringbold+ 2026 HAT-P-30b (2601.13104): neither fits H-.
  No JWST retrieval with Saha n_e for Na and K was found.
- Q7: Mollière+ 2020 and the Nasedkin+ 2024 HR 8799 retrieval paper were not read. "Nasedkin 2024" in the table is the
  JOSS note on the pRT retrieval module (2309.06755), which has no Guillot ranges.
- Q7: no prior range is documented for Guillot in the pRT docs; ranges come from papers that used pRT.
- All JWST-era arXiv IDs with 26xx numbers resolved and were read from arxiv.org PDFs.
