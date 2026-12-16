# Outside review of the cold spot-check statistic

The review of vulcan-retrieval commit `b222a6c` (the mean-shift statistic), as returned. What was done with it is in
`extensive_methods.md` "Sampler and warm starts" and in vulcan-retrieval commit `7cca28e`.

1. **Fine — `warm_checks.py:134–193, 207–229`.** The statistic is correct. Posterior weights enter once through sampling, duplicates retain their multiplicity, and both means use exactly the cold-certified draws. The denominator is the full weighted posterior standard deviation. The exponential normalization and ESS formula are correct. Zero certified rows produce null statistics and a failing warning.

2. **Should-fix — `warm_checks.py:192–193, 225`.** A genuine location bias can pass even without an unchanged mean. Using the saved WASP-39b posterior and run seed, I injected a −0.1 standardized `s_o` tilt. The mean moved −0.114σ (passes), but q16 moved −0.170σ (previously fails), lowering the reported S/O bound by **9.4%**. This is a material interval error. Consider a separately calibrated S/O-only endpoint check, or changes in cumulative probability at the original endpoints.

3. **Should-fix — `warm_checks.py:210, 225–229`.** Severe weight concentration can pass. In a synthetic stress test on those same draws, giving one near-central row ΔL = +7.25 left the worst chemistry mean at 0.109σ, while effective sample size fell to 4.2 of 1,484 and S/O q16 moved +0.501σ. This is potentially serious, although the simulated positive discrepancy exceeds the measured maximum of +2.63. A conservative minimum ESS or maximum normalized-weight guard would catch this failure cheaply.

4. **Should-fix — `mean_shift_sim.py:22–23, 32–56`; `constants.py:116–126`.** I reproduced the published simulation output. The weighting, duplicate handling and statistics agree with production. However, **all 12,000 trials failed the separate 15% lost-row guard**. The quoted 1.4% false-alarm and 92.6% detection rates describe the shift statistic alone. An additional simulation with 8% independent losses gave approximately 1.0% and 93.4%, supporting the choice. Also, the +0.2 tilt produces an actual population mean shift of +0.169σ on this skewed posterior. Test negative tilts too.

5. **Should-fix — `tests/test_run_nautilus_main.py:194–236, 288–345`.** The matched-row test genuinely catches inclusion of lost rows, deduplication and use of the certified-subset sigma. Its equal posterior weights cannot catch an unweighted full-posterior sigma, and ΔL = 50 saturates the reweighting. Add unequal posterior weights, moderate likelihood differences, a negative winning shift, and a case where the percentile fails but the chemistry mean passes. The current tests could retain the old warning criterion unnoticed.

6. **Fine — `warm_checks.py:53–64, 306–323`.** I checked an actual legacy record. `_spot_line` handles the missing key correctly, and `raise_if_failed` preserves historical warnings without applying the new threshold retrospectively. A legacy-record regression test would be worthwhile.

7. **Should-fix — `docs/method.md:170–185`; `notes.md:726–735, 744–746`.** The main description and numerical results match. Clarify that C/O and S/O means are judged in **log coordinates** (`nautilus_report.py:227–228` reports exponentiated ratios). The notes’ claim that a full-batch failure establishes real bias contradicts the measured false-alarm rate. Also replace “same weights on both sides” with “same rows on both sides.”

No files changed. I reproduced the simulation and exercised the production statistic in memory, without running the file-writing pytest suite.