"""HD209458b: every stated choice of Xue et al. (orbit, trim, free LD) on the current light curves, with errors, all four checks. Writes out/hd209_xue.csv"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import ldfit as LF
rows = []
for V, t0, clip in (("HD209458b_F444W", 59889.72649, (0, 990)), ("HD209458b_F322W2", 59893.25125, (0, 1176))):
    vis = LF.Visit(V); a = vis.fit_all(); rp_a = np.array([r["rp"] for r in a])
    for name, orb, kept, free in (("our orbit+trim, LD free", None, None, True), ("Xue orbit+trim, MPS LD", "x", "x", False), ("Xue orbit+trim, LD free", "x", "x", True), ("Xue orbit only, LD free", "x", None, True)):
        v = LF.Visit(V)
        if orb: v.orb = dict(t0=t0, a=8.84, inc=86.74)
        if kept:
            k = np.ones(len(v.lc["t"]), bool); k[clip[0]:clip[1]] = False; v.kept = k
        rr = v.fit_all(free=free, rp0=rp_a); df = v.frame(rr); g = v.bar(df); ck = g["checks"]
        rows.append(dict(visit=V, run=name, offset=g["offset_ppm"], median=g["median_abs_resid_sigma"], frac2=g["fraction_beyond_2sigma"], ratio=g["median_error_ratio_ours_over_published"],
                         slope=g["slope_ppm_per_um"], slope_sig=g["slope_over_scaled_err"], passes=all(ck.values()), failing=",".join(k_ for k_, v_ in ck.items() if not v_)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("out/hd209_xue.csv", index=False)
