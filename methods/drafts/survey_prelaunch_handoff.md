# Sulfur survey: what is left before the big run

Decided by the maintainer in a methodology review on 2026-12-13. This is the work for the daw session. The review read the laptop checkout of vulcan-retrieval at `a67d58e`, which matched GitHub `main` (the four repos all equal `origin/main`), and vulcan-forward notes.

**The big run happens once, on all 14 planets, after every item in "Before the big run" is done.** No interim campaign on published spectra.

---

## Before the big run, in order

1. **In-house reductions (the next job).** Reduce all NIRSpec (G395H, G395M, PRISM) and NIRCam data with Eureka! at R100, following the BOWIE-ALIGN recipe (Ahrer et al. 2026), as decided in the Dec 10 decisions log. NIRISS SOSS and MIRI LRS keep their published spectra. The existing BOWIE-ALIGN files (HAT-P-30b, NGTS-2b, WASP-15b, and WASP-94Ab's G395H) are used as they are. The HAT-P-30b in-house check is the template: published bins recovered within 0.25-0.32 sigma. Then rebuild the ten `INTERIM` specs in `runs/survey/` on the new spectra, and drop the `INTERIM` headers.

2. **Starspot recheck, all 14 planets.** Read each planet's own JWST paper in full and confirm that none prefers an unocculted-spot solution on the data we fit, at about 3 sigma or more (the bar that dropped WASP-107b, 5.2 sigma). A planet over the bar is dropped, as the rule after the prior review says. Start with the two the notes never checked under that rule:
   - HAT-P-12b: Heinke et al. 2026 (A&A 710, A305; NIRISS, G395M, MIRI) and Crouzet et al. 2025 (G395M).
   - HAT-P-26b: Gressier et al. 2025 (AJ 170, 292; G395H).

   Only their abstracts were read, and they report no spot preference, so both will likely stay. NIRISS data (HAT-P-12b) matter most, since spots show most at short wavelengths.

3. **Install the CS2 opacity table on daw and the NAS.** This is vulcan-forward's HITRAN-built table: `fetch_hitran`, about 35 min and 389 MB (vulcan-forward notes, "HITRAN-built CS2 table"). It is not on the laptop's `data/exomolop/`. Its stated limits are the 296 K line list (a lower bound on CS2 opacity at 800-2000 K) and air broadening.

4. **Absorber screen, all 14 planets, full bands.** Run `validation/opacity_leave_one_out.py` on every planet over its whole fitted band, NIRISS (1-2.3 um) and MIRI (5-12 um) included, with CS2 among the species tested. The gate is min(5 ppm, 0.1 sigma) per bin, as before. Any species over the gate on any planet joins the shared molecule list for every planet, which keeps one list. The earlier screen covered only the six original planets over 2.3-5.25 um. Species to watch: CS2 (bands near 4.6 and 6.5 um) and C2H4 (10.5 um, in MIRI).
   - Why it matters: the report's unmodeled-absorber check (`constants.UNMODELED_VMR` = 1e-4 mean VMR) is too loose for CS2. vulcan-forward measured 1e-5 CS2 adding about 420 ppm at 4.5-4.7 um and about 593 ppm at 6.3-6.8 um. Passing that check does not make CS2 negligible.

5. **Extend the RT reference test to 5-12 um.** The petitRADTRANS fixtures (vulcan-forward notes, "RT validation and the exojax pin") cover 1-5 um only. The three MIRI planets (WASP-39b, HAT-P-12b, HD 209458b) are fitted to 12.05 um. Use the same setup and the same pass bars; it is a one-off CPU job.

6. **HD 189733b host-UV check (evidence for the UV rule).** Re-solve about 200 posterior rows of `hd189733b_all` (job 140338) with the published HD 189733 UV and reweight, as todo item 2 describes. The 48-row version moved s_o by -0.03 sigma. This is evidence, not a gate: the UV rule is decided (Decisions, 1).

7. **WASP-39b injection-recovery test.** Make synthetic data at a known S/O through the survey spec (`generate_synthetic_data`) and check that the truth lies inside the 95 % interval. This is the one validation of the method (todo item 3, step 2).

8. **Gate: `wasp39b_all`'s cold spot-check.** When the running WASP-39b fit finishes, its end-of-run spot-check (200 posterior rows re-solved cold, gate 0.1 sigma) is the start-dependence gate. If it passes, launch. If it fails, stop and report to the maintainer. HD 189733b already passes: 197 of 200 certified cold, worst shift 0.009 sigma.

9. **Update notes.md and todo.md** as listed under "Docs to change" below.

10. **Launch the big run:** all 14 planets, once, on the final data and the final molecule list.

---

## Decisions

1. **Host UV.** Use the host's own MUSCLES spectrum where one exists, else the MUSCLES star nearest in Teff. Either way it is scaled to sigma Teff^4 of the host with a blackbody tail, the recipe the case files already use. The papers' composite spectra (Tsai+2023 for WASP-39, Moses+2011 for HD 189733) are not used, because they are proxies too: Moses+2011 is eps Eri's UV with solar/10 above it.
   - The case files already follow this rule; no re-runs follow from it.
   - Replace the older recorded rule (own MUSCLES, else the paper's composite, else nearest Teff) in notes "Design records".
   - State the limitation: a Teff match ignores activity. HD 189733's proxy (HAT-P-26) gives 0.15-0.26x the published flux below 200 nm. WASP-39's (TOI-193) gives 2.4x at 10-121 nm and about 0.65x at Ly-alpha and 122-200 nm.

2. **Clouds.** Every planet gets the power-law cloud. A planet with MIRI data in the fit also gets one Mie condensate (`powerlaw_mie`), using the material its MIRI paper reports, else MgSiO3. MIRI is included wherever a public spectrum exists.
   - The case files already follow this rule: WASP-39b and HAT-P-12b MgSiO3, HD 209458b Mg2SiO4.
   - Replace the older recorded rule (Mie in place of the power law, only where a silicate feature is reported) in notes "Design records".
   - Reason: unconstrained cloud freedom moves S/O (on WASP-39b the cloud law alone moved it from x0.17 to x2.70), and this matches the baseline-plus-coverage practice of Dubey et al. 2026.

3. **Which planets measure S/O.** Run all 14. After the runs, class each planet's S/O as measured, a limit, or unconstrained, by how far its posterior narrows from the prior. There is no pre-run per-planet contrast gate: drop step 1 of todo item 3 (`so_contrast.py`) and keep step 2, the injection test.
   - Context: 7 planets have data below about 2.3 um (WASP-39b, HAT-P-12b, TOI-1130b, WASP-166b, WASP-94Ab, WASP-96b, Kepler-12b). The other 7 do not: HAT-P-26b, HAT-P-30b, NGTS-2b, WASP-15b and WASP-127b have G395H only; HD 189733b and HD 209458b have NIRCam only.

4. **Tirr prior.** Keep the wide prior, [0.4, 1.4] x sqrt(2) Teq. Do not reweight to a "physical" Tirr prior after the run (drop that part of todo item 4). Report each planet's S/O-Tirr correlation and quote S/H beside S/O.
   - Reason: 1D limb fits run cooler than Teq, so a tight prior could bias S/O.
   - On HD 189733b the s_o-Tirr correlation is 0.80, and 0.67 for ln S/H-Tirr.

5. **Terminator geometry.** Keep one 83 deg column (f_diurnal 1.0) for all 14 and state it as a limitation, with no sensitivity fit. The v5 fixed-parameter checks give its size: dayside geometry moves the SO2 band by -122 ppm (3.8 sigma), and two limbs at +/-150 K move it by -98 ppm (3.7 sigma).

6. **Molecules in the RT.** Covered by steps 3 and 4 above. HSO stays out: no line list exists anywhere. State it as a limitation, covered by each run's report check. (HSO reached 2.4e-4 on WASP-39b in a withdrawn grey-deck fit.)

7. **Start dependence (two steady states).** Rely on the built-in end-of-run cold spot-check for every planet, with `wasp39b_all` as the launch gate (step 8). There is no separate todo-item-1 measurement. A planet that fails later is disclosed.

8. **Data.** Wait for the in-house reductions (step 1) and run once on them.

9. **Starspots.** The rule after the prior review stands, with the bar stated: drop a planet only if its own JWST paper prefers a spot term on the data fitted at about 3 sigma or more. Recheck all 14 (step 2). Remove the older "kept with a note (WASP-107b, HAT-P-26b, HAT-P-12b)" wording from notes.

10. **TOI-1130b stays in.** At 19.8 M_E (0.062 M_J) it passes the 0.05 M_J floor, as HAT-P-26b (18.6 M_E) does. Fix the stale "TOI-1130b (a mini-Neptune) left out" line in the census section of notes.

11. **RT past 5.3 um.** Covered by step 5 above.

12. **The maintainer accepts re-running every planet once.** That one run is the big run.

---

## Docs to change (vulcan-retrieval)

- **notes.md "Design records":** replace the host-UV rule and the cloud rule with Decisions 1 and 2. Remove the "kept with a note" spot wording. Fix the TOI-1130b line. Record Decisions 3-5 and 7 where the survey's rules live.
- **notes.md "Physics assumptions and limitations":** add the UV activity mismatch, the single 83 deg column, HSO with no line list, the CS2 table's 296 K lower bound, and the loose 1e-4 unmodeled-absorber threshold.
- **notes.md "Current state":** it still describes the WASP-39b and HD 189733b runs as just started, while "Runs" already holds `hd189733b_all`. Bring it up to date.
- **todo.md:**
  - Item 1: replace the separate measurement with the `wasp39b_all` spot-check gate.
  - Item 2: the decision is made (Decision 1); keep only the 200-row check as evidence.
  - Item 3: drop step 1, keep step 2 (the injection test).
  - Item 4: drop the Tirr-prior reweight; keep the per-planet correlation, S/H beside S/O, and the `wasp39b_all` checks (fit_quality per group, s_o against log10X_mie, a reweight without MIRI).
  - Add steps 1-5 and 7 above.
- **The 14 vulcan3 configs `data/survey/*/*_survey.yaml`:** the comment "P 100 bar .. 1e-9 bar" is stale. `P_t` is 1e-2 dyn/cm^2, which is 1e-8 bar.

## Reported with the results (no action before launch)

- Per planet: S/O class (measured, limit or unconstrained); S/O-Tirr correlation; S/H beside S/O; the cold spot-check numbers.
- On the three MIRI planets, the s_o against log10X_mie check from todo item 4.
- Stated limitations: one 1D 83 deg limb; Teq-matched UV proxies; HSO; the CS2 lower bound; room-temperature UV cross sections; solar (not host) ratios; a diagonal likelihood; the four planets above 1500 K (HAT-P-30b, NGTS-2b, WASP-15b, WASP-94Ab), whose S/O may be a limit only.

## Already decided, not reopened

Fixed mass (`infer_lnM: false`; on v5 a +1 sigma mass in the RT moved CO2 by 3.9 sigma). The published errors with no inflation. No unocculted-spot term and no cloud fraction. The Guillot T-P profile. The 2025 SNCHO network with the HCN row as kept. 100 RT layers, 10 bar to 1e-8 bar. `count_max` 10000, rtol 0.2. Warm starts. Kepler-12b on diagonal errors. Offsets +/-600 ppm per group.

## Housekeeping (laptop only, not for the daw session)

The laptop's vulcan-retrieval checkout is stuck in a stash pop from today's 15:09 pull:
- Four conflicted docs: `docs/code.md`, `docs/gpu.md`, `docs/method_summary.md`, `docs/tutorials/04_run_spec.md`.
- `stash@{0}` still holds the old edits.
- An empty leftover `.git/claude-commit.lock` dated Nov 18.

The maintainer resolves this by hand.

## Not found

The review written after the HD 189733b run, which advised not launching the survey yet, was not on the laptop or in claude.ai chats or artifacts. It is probably in a daw session or a daw scratch folder. Its conclusions appear in todo items 2-4, which are covered above. If it holds anything else, add it here.
