"""Verdict per visit and order from metrics.csv.

Selection judged: order 1 on the retrieval-window bins (win_*), order 2 on the whole order (not in the retrieval fit).
Shape fail: S >= 0.3 or F >= 0.3 (median per-bin errors, offset removed) AND above chance: permutation p < 0.0025 (Bonferroni, 0.05/20; 2000
permutations of the normalised per-bin change; about 20 alternatives per visit). Error fail: |E| >= 0.10.
Two verdict sets: 'all' (every alternative in the set) and 'fixed' (no alternative that adds a free parameter:
quadratic baseline, prior-widened or free limb darkening, step terms).
Kept out of the set, still printed: trim_p60m (an extreme trim); orbit_bm/bp (1-sigma posterior orbit, a statistical shift,
not a choice); the WASP-96b step terms (Radica et al. 2023 disfavour a jump); WASP-96b ld_free (56 of 119 bins at the
u1 = 0 bound, its error is not usable); an orbit the white-light fit rejects (white-light dchi2 >= 25 above production's, in
production scatter units).
"""
import pandas as pd

import rb

pd.set_option("display.width", 250)
M = pd.read_csv(f"{rb.OUT}/metrics.csv")
S_MAX, F_MAX, E_MAX, P_MAX, WHITE_REJECT = 0.3, 0.3, 0.10, 0.0025, 25.0
ADDED = ("base_quad", "ld_prior0.1", "ld_prior0.2", "ld_free", "event_step")
rows = []


def judge(use, o):
    s = use.S_ >= S_MAX
    f = use.F_ >= F_MAX
    shape = (s & (use.pS_ < P_MAX)) | (f & (use.pF_ < P_MAX))
    sf = use[shape].sort_values("S_", ascending=False)
    ef = use[use.E_.abs() >= E_MAX].sort_values("E_", key=abs, ascending=False)
    noise = use[(s | f) & ~shape] if False else use[(s | f) & (shape == False)]  # noqa: E712
    return sf, ef, noise


for (t, o), g in M.groupby(["target", "order"]):
    g = g.copy()
    pre = "win_" if o == "order1" else ""
    g["S_"], g["F_"], g["E_"] = g[pre + "S"], g[pre + "F"], g[pre + "E"]
    g["pS_"], g["pF_"] = g[pre + "p_S"], g[pre + "p_F"]
    g["sl_"], g["sg_"] = g[pre + "slope"], g[pre + "sig_slope"]
    excl = g["alt"].isin(["trim_p60m", "orbit_bm", "orbit_bp"])
    excl |= t.startswith("WASP-96b") & (g["alt"].str.startswith("event_step") | (g["alt"] == "ld_free"))
    rej = g["white_dchi2"] >= WHITE_REJECT
    base_use = g[(excl == False) & (rej == False)]  # noqa: E712
    added = base_use.alt.str.startswith(ADDED)
    out = {}
    for name, use in (("all", base_use), ("fixed", base_use[added == False])):  # noqa: E712
        sf, ef, noise = judge(use, o)
        out[name] = (sf, ef, noise, use)
    sf, ef, noise, use = out["all"]
    sff, eff, _, usef = out["fixed"]
    worst = use.loc[use.S_.idxmax()]
    worstE = use.loc[use.E_.abs().idxmax()]
    rows.append(dict(
        visit=t.replace("_SOSS", ""), order=o, judged="retrieval window" if o == "order1" else "whole order (not fitted)",
        shape_all="ROBUST" if sf.empty else "SENSITIVE", err_all="ROBUST" if ef.empty else "SENSITIVE",
        shape_fixed="ROBUST" if sff.empty else "SENSITIVE", err_fixed="ROBUST" if eff.empty else "SENSITIVE",
        worst_S=f"{worst.alt} {worst.S_:.2f}", worst_E=f"{worstE.alt} {worstE.E_:+.2f}",
        shape_fail_all="; ".join(f"{r.alt} S={r.S_:.2f} F={r.F_:.2f} slope={r.sl_:+.0f}+-{r.sg_:.0f} p={min(r.pS_, r.pF_):.3f}"
                                 for r in sf.itertuples()),
        shape_fail_fixed="; ".join(f"{r.alt} S={r.S_:.2f} F={r.F_:.2f}" for r in sff.itertuples()),
        below_chance="; ".join(f"{r.alt} S={r.S_:.2f} p={r.pS_:.3f}" for r in noise.itertuples()),
        error_fail_all="; ".join(f"{r.alt} {r.E_:+.2f}" for r in ef.itertuples()),
        error_fail_fixed="; ".join(f"{r.alt} {r.E_:+.2f}" for r in eff.itertuples()),
        orbit_rows="; ".join(f"{r.alt} S={r.S_:.2f} F={r.F_:.2f} E={r.E_:+.2f} whiteDchi2={r.white_dchi2:+.0f}"
                             for r in g[g.alt.str.startswith("orbit_")].itertuples()),
        outside_set="; ".join(f"{r.alt} S={r.S_:.2f} F={r.F_:.2f} E={r.E_:+.2f}" for r in g[excl].itertuples()
                              if r.S_ >= S_MAX or r.F_ >= F_MAX or abs(r.E_) >= E_MAX)))
V = pd.DataFrame(rows)
V.to_csv(f"{rb.OUT}/verdict.csv", index=False)
for r in V.itertuples():
    print(f"== {r.visit} {r.order} [{r.judged}]: ALL shape {r.shape_all}, err {r.err_all} | FIXED-parameter shape {r.shape_fixed}, "
          f"err {r.err_fixed}\n   worst S: {r.worst_S} | worst E: {r.worst_E}\n   shape fails (all): {r.shape_fail_all}\n"
          f"   shape fails (fixed): {r.shape_fail_fixed}\n   S>=0.3 but not above chance: {r.below_chance}\n"
          f"   error fails (all): {r.error_fail_all}\n   error fails (fixed): {r.error_fail_fixed}\n   orbit rows: {r.orbit_rows}\n"
          f"   outside set: {r.outside_set}")
