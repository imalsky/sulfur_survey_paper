**Keep the cold spot-check on every planet, warn and report, and drop the campaign-wide launch gate.** I would also avoid automatically aborting individual runs.

### 1. What it protects against

Warm starts make the likelihood and rejection decisions dependent on evaluation order. The chemistry convergence certificate does not guarantee a unique solution.

- **WASP-39b:** 4 of 41 draws certified both ways reached two distinct steady states, separated by 39–69 ppm. Both persisted through another 8,000–10,000 accepted steps. These were exploration draws, so their posterior importance remains uncertain (`notes.md:657–668`).
- **Actual posterior checks:** HD 189733b shifted only 0.009σ, whereas an earlier WASP-39b power-law fit shifted 0.116σ (`notes.md:204–206,239–240`).

The check measures marginal quantile shifts through cold likelihood reweighting, separately flags over 15% uncertified posterior weight, and probes 100 warm-rejected draws. It cannot exclude missed modes or changes in joint posterior structure (`docs/method.md:162–181`).

### 2. What a referee could say

> Your likelihood depends on sampling history, and you have demonstrated multiple stable chemical solutions at identical parameters. How have you established that this does not bias individual abundances or the inferred population trend?

Removing the check leaves no direct, planet-specific answer. A successful WASP-39b check cannot establish robustness across different atmospheric regimes.

### 3. What it costs

**Measured HD 189733b overhead: 19.8 minutes, approximately 2.2% of total wall time.** The check took 1,187 seconds against 14.44 hours of sampling (`scratch/hd189_result/spot_check.json:17`; `notes.md:233`).

That is one padded cold batch. Its fractional cost varies by planet.

### 4. Why warn instead of abort?

WASP-107b initially shifted −0.135σ. Rechecking the same draws at the same cap gave a worst shift of +0.078σ, and at 10,000 steps −0.076σ. The diagnostic itself has measurable scatter (`notes.md:634–656`).

Retain both warning thresholds, prominently flag affected planets, and investigate before accepting their scientific conclusions. Preserve completed runs.

This matches the existing code and sampler policy (`CLAUDE.md:118–122`; `src/retrieval_framework/warm_checks.py:148–159,203–216`). I would change only the campaign-level decision in `scratch/paper_tests/plan/survey_prelaunch_handoff.md:30`.

**A roughly 2% validation cost is worth paying. A noisy 200-row diagnostic is too weak to veto an entire survey.**