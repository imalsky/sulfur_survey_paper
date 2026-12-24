"""Slope of our own spectrum's change (variant - (a)) in ppm/um with error, and the per-visit rows of the LD test. Writes out/ld_summary.csv"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
from ldfit import wline
VS = ["WASP-80b_F322W2", "GJ3470b_F322W2", "WASP-107b_F322W2", "WASP-39b_F322W2", "HD209458b_F322W2", "HD189733b_F322W2"]
dsum = pd.read_csv("out/ld_d_summary.csv").set_index("visit"); rows = []
for V in VS:
    sc = json.load(open(f"out/ld_{V}_scen.json")); a = pd.read_csv(f"out/ld_{V}_a.csv"); w = (a.wave_low + a.wave_hig) / 2
    row = dict(visit=V)
    for k in ("a", "b", "c"):
        if k in sc:
            for kk, n in (("slope", "slope"), ("slope_sig", "slope_sig"), ("slope_err", "slope_err"), ("offset", "offset"), ("med", "med"), ("ratio", "ratio")): row[f"{k}_{n}"] = sc[k][kk]
            row[f"{k}_chi2s"] = sc[k]["chi2s"]
    for k, f in (("b", f"out/ld_{V}_b.csv"), ("c", f"out/ld_{V}_c.csv"), ("d_own", f"out/ld_{V}_d_own.csv"), ("d_joint", f"out/ld_{V}_d_joint.csv")):
        try: v = pd.read_csv(f)
        except FileNotFoundError: continue
        dd = v.d_ppm.values - a.d_ppm.values; e = np.maximum(2 * v.rp.values * v.err.values * 1e6, 2 * a.rp.values * a.err.values * 1e6)
        s, se, m = wline(w.values, dd, e); row[f"chg_{k}_slope"] = s; row[f"chg_{k}_err"] = se; row[f"chg_{k}_mean"] = np.average(dd, weights=1 / e ** 2)
    o = dsum.loc[V]
    for k in ("own", "joint"):
        for n in ("du1", "du2", "dchi2", "slope", "slope_sig", "slope_err", "offset", "med", "ratio"): row[f"d_{k}_{n}"] = o[f"{k}_{n}"]
    rows.append(row)
df = pd.DataFrame(rows); df.to_csv("out/ld_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 99)
print(df.set_index("visit").T.round(2).to_string())
print("sum joint dchi2", df.d_joint_dchi2.sum(), "sum own dchi2", df.d_own_dchi2.sum())
