You are an independent expert reviewer of a JWST exoplanet atmosphere survey: transit data reduction (Eureka!), and photochemical-kinetics retrievals (a JAX port of VULCAN inside a nested sampler). Read-only. Check things yourself in the files; do not take any statement of mine as given.

## What to read (all under sulfur_survey_paper unless noted)
- `oracle.md` (the goal), `methods.md` (the main rules), `extensive_methods.md` (the detail), `errors_found.md`, `notes.md` (methods tried).
- `records/retrieval_method_checks/pre_final_review/findings.txt` and the `.out` files beside it (a review of a stopped 46 h WASP-39b run).
- `records/reduction_recipe_notes/reviews/jump_rule_review.md` (your earlier answer on the cosmic-ray step).
- `records/retrieval_method_checks/spots/starspot_term_review.md`.
- The retrieval repo: vulcan-retrieval (`notes.md` sections "Design records", "Warm starts", "Sampler", "Runs"; `src/retrieval_framework/`; `runs/survey/*.yaml`; the spec builder at sulfur_survey_paper `code/retrieval_spec_builder/`).

## Part 1: a pass through the full methods
Read `methods.md` and `extensive_methods.md` end to end as a referee would. List anything that is weird, wrong, internally inconsistent, unusual for the field without a stated reason, or likely to draw a referee's objection. For each: where it is (heading), why it is a problem, how serious (blocks the survey / should fix / minor), and the fix you would make. Also list the three to five things a referee would attack first. Do not list style points.

## Part 2: straggling decisions before the survey runs
The maintainer wants every open choice closed with the simplest option the field supports, and nothing custom. Give one recommendation each, with your confidence and the precedent:

A. **Cosmic-ray (jump) step.** No custom Stage 1. Only in-pipeline options: (i) the default sigma clipping at a lower threshold (which value, one for all modes or one per instrument as published files do: NIRCam 6, MIRI 7-8, G395 6-10); (ii) two-point difference forced on every file (`minimum_sigclip_groups` above the file length) at threshold 10; (iii) skip the step and rely on later outlier rejection. Tests in hand on WASP-15b G395H (44 groups): sigma clipping at 15 flags 0.0023/0.0023/0.0014 of pixels by file; two-point difference at 15 flags 0.0051/0.0051. A rerun of the whole visit with two-point difference is in progress. What pass criterion should decide between (i) and (ii)?

B. **CS2.** The kinetics network makes CS2, but no fit has CS2 opacity (the only table is 296 K HITRAN, air-broadened). WASP-80b (824 K) is in the sample with NIRCam F322W2 and F444W; its paper (arXiv:2604.13168) reports CS2 at 4.6 and 6.5 um with ln B 17.9. A CS2 mixing ratio of 1e-5 adds about 420 ppm at 4.5-4.7 um in our forward model. Options: add the room-temperature table to every fit; leave CS2 out of every fit and state it; leave CS2 out and drop WASP-80b (it was left out once before for this reason). Is a hot CS2 line list available (ExoMol, HITEMP, other) that we missed?

C. **The cold spot-check** (end of each run: about 1484 posterior rows re-solved from a cold start; the run is a hard error if any of 13 parameters x 3 quantiles moves by more than 0.1 sigma, or if more than 15 % of the weight fails to certify). The review's simulation (`spot_sim_dups.out`) says that with no real bias a WASP-39b-like posterior passes only 22 % of the time, driven by rare rows that fit better cold. What statistic and limit would you use so that the check stops real warm-start bias and not its own sampling noise? Keep it simple.

D. **Outlier bins** are now listed and never dropped; **reference abundances** are solar (Lodders 2020); **no spot term** in the main fit with a sensitivity test per planet; **MIRI bins only from 5 to 10 um**. Say if any of these four is a mistake.

E. **Mie cloud on MIRI planets only**, power-law haze elsewhere; the review finds the Mie parameters unconstrained on WASP-39b and S/O 1.55 against 2.03 between Mie bins. With MIRI cut at 10 um, should every planet use the same cloud (power law), for "one method for every planet"?

F. **Unmodelled species.** On the WASP-39b best-fit column the kinetics gives S 1.2e-4, S2 6.6e-5 and HSO 5.9e-6 mean mixing ratio at 1e-5 to 1e-2 bar, none with opacity in the fit (SO2 is 4.9e-6). Does any of these matter at 1-10 um at R 100, and what should be stated?

G. Anything else that must be decided or tested before 15 planets x about 46 GPU-hours are spent.

## Form of the answer
Plain technical English. Part 1 as a numbered list, most serious first. Part 2 as A-G, each: recommendation in one line, then at most five lines of reasons, confidence, sources (arXiv ids, URLs, file:line). Under about 1500 words in total. Say "not verified" where you could not check.
