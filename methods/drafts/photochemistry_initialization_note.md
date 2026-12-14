# A simple, defensible fix for failed photochemical starts

**Recommendation: keep the working warm-start path, and fall back to a fresh thermochemical-equilibrium start at the draw's actual composition whenever that path fails. Then run the ordinary photochemical solve to convergence.**

This is the smallest change that addresses the artificial rejection. The equilibrium state supplies initial abundances; the final atmosphere still comes from your full kinetics, mixing, and photolysis equations.

## What other people actually do

| Source | Documented practice |
|---|---|
| **VULCAN source and README** [1] | Uses FastChem for equilibrium initialization. The current configuration combines `ini_mix = 'EQ'`, photochemistry, and the 2025 S-N-C-H-O network, with custom elemental abundances available. |
| **Konings et al. (2025), WASP-107b, Section 2.3** [2] | Adjusts the elemental mixture to each metallicity and C/O, then starts VULCAN from chemical-equilibrium abundances. Their 900-model grid feeds a nested-sampling retrieval; chemistry is not recomputed at every likelihood call. |
| **Cañas et al. (2026), TOI-5205b, Section 4.2** [3] | Initializes FastChem at the specified elemental abundances, then evolves the S-N-C-H-O photochemical network. They also explore sulfur enhancements. |

**The published precedent is target-composition equilibrium initialization.** The automatic warm-to-cold fallback is my implementation recommendation. I did not find published validation of your specific oxygen-compensation formula.

## 1. Replace the failed-start rejection with one fallback

Use your existing gas-phase equilibrium initializer. Supply the draw's temperature-pressure profile and complete target elemental composition. Both paths must represent the same intended elemental inventories and boundary conditions. Apply the same final convergence requirements.

```python
result = try_existing_warm_path(theta)
if not result.converged:  # includes failure to construct a valid start
    initial = equilibrium_at_target_composition(theta)
    result = solve_full_photochemistry(initial, theta)
if not result.converged:
    raise UnresolvedChemistry(theta)  # halt; do not translate to -inf
return likelihood_from_converged_state(result)
```

This bypasses the failing rescaling completely on those draws. FastChem is the literature example; you need not replace an already reliable equilibrium routine.

**Cheapest check:** attempt the seven known failures first. Record whether they converge and the additional runtime. I am **unsure** whether cold starts will rescue all of them.

## 2. Treat column compensation as an optional speed improvement

The fallback works with your existing initializer, so the column-total change is unnecessary for this first fix. It may reduce fallback frequency, but matching column totals alone does not demonstrate that the final solution is independent of initialization.

**Cheapest check:** benchmark the fallback first. Also time direct equilibrium starts against the complete two-stage workflow; if competitive, starting every draw from equilibrium is simpler still.

## 3. Do one small comparison before production

Replay the existing 98 draws. Where warm starts succeed, compare their converged solutions against independent target-equilibrium starts. Include cool/low-Kzz cases, high C/O, the actual 300× metallicity boundary, S/O extremes, and a few posterior draws. The 1000× tests are outside the stated prior.

Check elemental budgets, the existing steady-state diagnostics, abundance profiles, binned spectra, and the actual log-likelihood at identical nuisance parameters. A practical initial requirement is **|Δln L| < 0.1**; tighten this for precise evidence comparisons. This is a proposed numerical budget, not a published standard. Extend and tighten the hardest solves to check premature stopping.

**Cheapest check:** begin with the seven failures and several successful neighbors. I am **unsure** that this network has a unique steady state; persistent warm/cold disagreements require investigation.

If both routes fail, resolve the numerical problem before trusting the retrieval. Assigning `-inf` would retain the unwanted exclusion. Rerun any retrieval affected by that exclusion.

## Sources

1. VULCAN: [README](https://github.com/shami-EEG/VULCAN/blob/master/README.md) and [configuration](https://github.com/shami-EEG/VULCAN/blob/master/vulcan_cfg.py).
2. Konings et al. (2025), [WASP-107b retrieval methodology, Section 2.3](https://arxiv.org/html/2508.00177v1#S2.SS3).
3. Cañas et al. (2026), [GEMS JWST: TOI-5205b, Section 4.2](https://doi.org/10.3847/1538-3881/ae4976).
