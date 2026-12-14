You are an independent referee for the methodology of a JWST transmission-spectroscopy survey of 14 hot giant planets whose headline quantity is the elemental sulfur-to-oxygen ratio (S/O). Read only; edit nothing.

Read first, in this repo (vulcan-retrieval):
- scratch/paper_tests/plan/survey_prelaunch_handoff.md: the maintainer's current decisions and pre-launch steps (the newest document; where it conflicts with older files, it wins).
- scratch/paper_tests/plan/survey_methodology.md and survey_summary.md: the methods draft (partly stale; e.g. it says 16 planets, the sample is now 14).
- notes.md sections "Design records", "Physics assumptions and limitations (read before publishing a number)", "Runs" (the survey entries, e.g. hd189733b_all, and the WASP-39b entries), "Warm starts", "Evidence behind the rules".
- runs/survey/*.yaml (the 14 run specs), data/survey/<planet>/*_survey.yaml (each planet's photochemistry config), docs/method.md.
- scratch/reductions/RECIPE_USED.md and scratch/survey_decisions/eureka_recipe/recipe.md (the in-house JWST reduction recipe), scratch/survey_decisions/literature/answers.md.
- todo.md (open work).

The model: nested sampling (nautilus) where every draw runs a full 1D photochemical-kinetics solve (VULCAN 3, the 2025 SNCHO network) on a Guillot T-P profile, then correlated-k transmission (ExoJAX); free parameters metallicity, C/O, S/O, Kzz, Guillot terms, reference radius, a power-law haze, plus one Mie condensate on planets with MIRI data; per-visit/detector offsets integrated out.

Decided by the maintainer today, in addition to the handoff (do not re-argue them, but do flag a consequence they miss):
- In-house Eureka! reductions at R100 of every public NIRSpec (G395H, G395M, PRISM) and NIRCam visit, each visit/detector its own offset group; NIRISS SOSS and MIRI LRS stay published; BOWIE-ALIGN's four published Eureka! spectra used as they are.
- Orbit fitted in-house from the white light, one orbit shared by all visits of a planet.
- Errors: the light-curve fit's own error multiplier (scatter-scaled) inside the reduction; no inflation in the retrieval.
- Pass bar for an in-house spectrum to replace the published one: median |diff| < 0.5 sigma, < 5% of bins beyond 2 sigma after one constant offset per group, error ratio 0.7-1.4; HD 189733b compared with Zhang et al. 2025's uncorrected spectrum.
- No starspot term for any planet; a planet is dropped if its own JWST paper prefers unocculted spots at >= 3 sigma on the data fitted; HD 189733b kept with its F322W2 spot crossing masked in time.
- WASP-39b's G395H also re-reduced in-house.

Review the methodology as a whole, as a referee for a journal would, before a single one-shot run of all 14 planets. Cover: (1) whether the inference can support "S/O measured / limit / unconstrained" per planet and a population comparison, and what would make a referee reject it; (2) the data homogeneity choices; (3) the physics and their stated limitations (UV proxies, one 83 deg column, clouds, the opacity list and the absorber screen, missing species, temperature range); (4) the sampler and the warm-start/spot-check gate, priors (wide Tirr) and the S/O-Tirr degeneracy; (5) validation: what the pre-launch list (handoff "Before the big run") lacks or does not need; (6) inconsistencies between the documents and the specs/configs.

Label each point verified (you read the file, cite file:line) or inferred. Rank by how much it threatens the paper's main claim. Under 1500 words. End with: the top 5 changes before launch, and the top 5 limitations the paper must state.
