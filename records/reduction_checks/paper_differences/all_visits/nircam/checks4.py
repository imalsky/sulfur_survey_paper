"""All four compare.py checks for the runs that could remove each accepted NIRCam row's cause, on the current light curves
(old products for the row-step row). Writes out/checks4.csv"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C, ldfit as LF
rows = []
def rec(visit, run, g, note=""):
    ck = g["checks"]
    rows.append(dict(visit=visit, run=run, offset=g["offset_ppm"], median=g["median_abs_resid_sigma"], frac2=g["fraction_beyond_2sigma"], ratio=g["median_error_ratio_ours_over_published"],
                     slope=g["slope_ppm_per_um"], slope_sig=g["slope_over_scaled_err"], passes=all(ck.values()), failing=",".join(k for k, v in ck.items() if not v), note=note))
    print(rows[-1], flush=True)
def frame_rc(visit, case, vis):
    d = pd.read_csv(f"out/paper_{visit}_{case}.csv")
    return pd.DataFrame(dict(rp=d.rp, err_lo=d.rp_err, err_hi=d.rp_err, scatter_mult=1.0, wave_low=vis.lc["edges"][:, 0], wave_hig=vis.lc["edges"][:, 1]))
for V, cases in (("GJ3470b_F322W2", ["base", "ld_theirs", "pegasus_all", "eureka_all", "quad_pegasus_all", "eureka_but_ld"]),
                 ("GJ3470b_F444W", ["base", "ld_theirs", "pegasus_all", "eureka_all", "eureka_but_ld"]),
                 ("WASP-107b_F322W2", ["base", "sys_quad", "eureka_all", "eureka_all_quad"]),
                 ("WASP-80b_F322W2", ["base", "ld_theirs", "all_theirs"])):
    vis = LF.Visit(V)
    for c in cases:
        try: rec(V, "rc:" + c, vis.bar(frame_rc(V, c, vis)))
        except FileNotFoundError: print("missing", V, c)
for V in ("WASP-80b_F322W2", "WASP-107b_F322W2", "GJ3470b_F322W2", "WASP-39b_F322W2", "HD209458b_F322W2", "HD189733b_F322W2"):
    vis = LF.Visit(V)
    for k in ("a", "b", "c"):
        try: df = pd.read_csv(f"out/ld_{V}_{k}.csv")
        except FileNotFoundError: continue
        rec(V, {"a": "current driver", "b": "paper LD alone", "c": "LD free per channel"}[k], vis.bar(df))
# HD209458b: old LC (no row step) at the new orbit, old LC at old orbit; F444W current and every stated choice of Xue
for V in ("HD209458b_F322W2", "HD209458b_F444W"):
    s = C.load_settings(V, "nrcalong"); top = L.topdir(V); otop = L.old_topdir(V); per = s["period"]
    lcn, lco = L.load(top), L.load(otop); orn = L.orbit_of(json.load(open(f"{top}/orbit.json"))); oro = L.orbit_of(L.old_orbit_record(V))
    kn = L.driver_kept(s, top, lcn["t"]); ko = L.driver_kept(s, otop, lco["t"])
    rec(V, "current LC, current orbit", L.bar(L.fit_all(s, lcn, orn, per, kept=kn.copy()), s))
    rec(V, "old LC (no row step), new orbit", L.bar(L.fit_all(s, lco, orn, per, kept=ko.copy()), s), "old Stage 4 pub, superseded folder")
    rec(V, "old LC (no row step), old orbit", L.bar(L.fit_all(s, lco, oro, per, kept=ko.copy()), s))
pd.DataFrame(rows).to_csv("out/checks4.csv", index=False)
