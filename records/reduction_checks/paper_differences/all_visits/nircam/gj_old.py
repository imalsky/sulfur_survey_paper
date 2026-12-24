"""GJ 3470b F322W2: the paper's Eureka!/Pegasus recipes (earlier slope-trace fit library) on the old Stage 4 pub light curves (before the row step) and on the current ones,
both at the current orbit. Writes out/gj_old.csv"""
import sys, importlib.util, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
import lib as L, compare as C, ldfit as LF
R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/GJ3470b_checks/f322w2_slope"
sys.path.insert(0, R)
spec = importlib.util.spec_from_file_location("rc", f"{R}/run_cases.py"); rc = importlib.util.module_from_spec(spec); spec.loader.exec_module(rc); F = rc.F
V = "GJ3470b_F322W2"; s = C.load_settings(V, "nrcalong"); top = L.topdir(V); otop = L.old_topdir(V); vis = LF.Visit(V)
orn = L.orbit_of(json.load(open(f"{top}/orbit.json"))); NEW = dict(F.OURS_ORBIT); NEW.update(t0=orn["t0"], a=orn["a"], inc=orn["inc"])
cur = rc.LC; old = F.load(L.lcpath(otop))
rows = []
for tag, lc in (("current LC (row step)", cur), ("old LC (no row step)", old)):
    rc.LC = lc
    for name in ("base", "ld_theirs", "pegasus_all", "eureka_all", "eureka_but_ld", "quad_pegasus_all"):
        c = dict(rc.CASES[name])
        if c.get("orbit") is None or c.get("orbit") is F.OURS_ORBIT: c["orbit"] = NEW
        rc.CASES["_t_" + name] = c
        df = pd.DataFrame([rc.one(("_t_" + name, ch)) for ch in range(rc.NCH)])
        f = pd.DataFrame(dict(rp=df.rp, err_lo=df.rp_err, err_hi=df.rp_err, scatter_mult=1.0, wave_low=vis.lc["edges"][:, 0], wave_hig=vis.lc["edges"][:, 1]))
        g = vis.bar(f); ck = g["checks"]
        rows.append(dict(lc=tag, case=name, offset=g["offset_ppm"], median=g["median_abs_resid_sigma"], frac2=g["fraction_beyond_2sigma"], ratio=g["median_error_ratio_ours_over_published"],
                         slope=g["slope_ppm_per_um"], slope_sig=g["slope_over_scaled_err"], passes=all(ck.values()), failing=",".join(k for k, v in ck.items() if not v)))
        print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv("out/gj_old.csv", index=False)
