"""Assemble table2.csv from the out/ files of the second round."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import ldfit as LF
VS = ["WASP-80b_F322W2", "GJ3470b_F322W2", "WASP-107b_F322W2", "WASP-39b_F322W2", "HD209458b_F322W2", "HD189733b_F322W2"]
ls = pd.read_csv("out/ld_summary.csv").set_index("visit"); dsum = pd.read_csv("out/ld_d_summary.csv").set_index("visit")
rows = []
def add(**k): rows.append(k)
LABEL = {"a": "(a) driver settings", "b": "(b) paper LD alone", "c": "(c) LD free per channel, q1 q2 in [0,1]", "d_own": "(d) one shift of u1,u2 per visit", "d_joint": "(d) one shift for all six visits"}
for V in VS:
    vis = LF.Visit(V); a_chi = ls.loc[V, "a_chi2s"]
    for k in ("a", "b", "c", "d_own", "d_joint"):
        f = f"out/ld_{V}_{k}.csv"
        try: df = pd.read_csv(f)
        except FileNotFoundError: continue
        g = vis.bar(df); ck = g["checks"]
        chi = {"a": ls.loc[V, "a_chi2s"], "b": ls.loc[V, "b_chi2s"] if "b_chi2s" in ls.columns else np.nan, "c": ls.loc[V, "c_chi2s"]}.get(k)
        if k == "d_own": chi = a_chi + dsum.loc[V, "own_dchi2"]
        if k == "d_joint": chi = a_chi + dsum.loc[V, "joint_dchi2"]
        extra = {"b": f"HD189733b: Zhang's Stagger u1 fixed, u2 free per channel (31 extra parameters)" if V.startswith("HD189733b") else ("none: this paper frees LD, so (b) = (c)" if V.startswith("HD209458b") else "")}.get(k, "")
        if k == "d_own": extra = "du1=%+.3f du2=%+.3f" % (dsum.loc[V, "own_du1"], dsum.loc[V, "own_du2"])
        if k == "d_joint": extra = "du1=%+.3f du2=%+.3f" % (dsum.loc[V, "joint_du1"], dsum.loc[V, "joint_du2"])
        chg = ls.loc[V].get(f"chg_{k}_slope", np.nan)
        add(section="ld_test", visit=V, run=LABEL[k], offset_ppm=g["offset_ppm"], median_abs_resid=g["median_abs_resid_sigma"], frac_beyond_2sigma=g["fraction_beyond_2sigma"],
            error_ratio=g["median_error_ratio_ours_over_published"], slope_ppm_per_um=g["slope_ppm_per_um"], slope_err_scaled=g["slope_err_scaled_ppm_per_um"], slope_sigma=g["slope_over_scaled_err"],
            passes_all_four=all(ck.values()), chi2_scaled=chi, dchi2_vs_a=(chi - a_chi) if chi == chi else np.nan,
            own_spectrum_change_slope=chg, own_spectrum_change_slope_err=ls.loc[V].get(f"chg_{k}_err", np.nan), own_spectrum_change_mean_ppm=ls.loc[V].get(f"chg_{k}_mean", np.nan), note=extra)
c4 = pd.read_csv("out/checks4.csv")
for _, r in c4.iterrows():
    if r.run in ("current driver", "paper LD alone", "LD free per channel"): continue
    add(section="accepted_row_runs", visit=r.visit, run=r.run, offset_ppm=r.offset, median_abs_resid=r["median"], frac_beyond_2sigma=r.frac2, error_ratio=r.ratio, slope_ppm_per_um=r.slope, slope_sigma=r.slope_sig,
        passes_all_four=r.passes, note=("fails: " + str(r.failing)) if not r.passes else "")
g4 = pd.read_csv("out/gj_old.csv")
for _, r in g4.iterrows():
    add(section="gj3470b_f322w2_recipes", visit="GJ3470b_F322W2", run=f"{r.case} on {r.lc}", offset_ppm=r.offset, median_abs_resid=r["median"], frac_beyond_2sigma=r.frac2, error_ratio=r.ratio,
        slope_ppm_per_um=r.slope, slope_sigma=r.slope_sig, passes_all_four=r.passes, note=("fails: " + str(r.failing)) if not r.passes else "")
hx = pd.read_csv("out/hd209_xue.csv")
for _, r in hx.iterrows():
    add(section="hd209458b_error_ratio", visit=r.visit, run=r.run, offset_ppm=r.offset, median_abs_resid=r["median"], frac_beyond_2sigma=r.frac2, error_ratio=r.ratio, slope_ppm_per_um=r.slope, slope_sigma=r.slope_sig,
        passes_all_four=r.passes, note=("fails: " + str(r.failing)) if not r.passes else "")
rs = pd.read_csv("out/rowstep_slope.csv")
for _, r in rs.iterrows():
    add(section="rowstep_change", visit=r.visit, run="new minus old LC, one orbit, block bootstrap", offset_ppm=r.mean_ppm, slope_ppm_per_um=r.slope_ppm_per_um, slope_err_scaled=r.slope_err, slope_sigma=r.slope_sig,
        note="mean err %.1f (%.1f sigma); see rowstep_slope.csv" % (r.mean_err, abs(r.mean_sig)))
pd.DataFrame(rows).to_csv("table2.csv", index=False); print(len(rows), "rows")
