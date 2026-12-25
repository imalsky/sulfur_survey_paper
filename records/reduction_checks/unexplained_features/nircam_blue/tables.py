"""Fitted data and posterior-mean model per bin for the finished runs with NIRCam or MIRI data, as CSV files.

model_ppm is the mean model without instrument offsets; offset_ppm is what the fit adds to the model for that instrument.
"""
from pathlib import Path

import numpy as np

V = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
OUT = Path(__file__).resolve().parent / "evidence"
for case in ("wasp80b", "hd189733b", "gj3470b"):
    run = V / "output/survey" / f"{case}_all_nautilus"
    o, p = np.load(run / "observations.npz"), np.load(run / "nautilus_posterior.npz")
    d = np.load(V / "scratch/survey_figures" / f"{case}_new" / "anchor_draws.npz")
    g = o["group"].astype(str)
    nn = [str(a) for a in p["nuisance_names"]]
    off = np.zeros((len(d["idx"]), len(g)))
    for j, n in enumerate(nn):
        if n.startswith("offset_"):
            off[:, g == n[7:]] = p["nuisance"][d["idx"], j][:, None]
    scale = 1.0 if np.abs(off).max() < 1 else 1e-6
    off = off * scale
    mu = d["mu"] - off
    m, s, om = mu.mean(0), mu.std(0), off.mean(0)
    r = (o["depth"] - m - om) / o["sigma"]
    with open(OUT / f"{case}_fit.csv", "w") as f:
        f.write("group,wl_lo_um,wl_hi_um,depth_ppm,sigma_ppm,model_ppm,model_spread_ppm,offset_ppm,residual_over_sigma\n")
        for i in range(len(g)):
            f.write(f"{g[i]},{o['wl_lo'][i]:.4f},{o['wl_hi'][i]:.4f},{1e6*o['depth'][i]:.1f},{1e6*o['sigma'][i]:.1f},{1e6*m[i]:.1f},{1e6*s[i]:.1f},{1e6*om[i]:.1f},{r[i]:.2f}\n")
    print(case, len(d["idx"]), "draws; chi2 of the mean model", {k: round(float((r[g == k] ** 2).sum()), 1) for k in dict.fromkeys(g)})
    for k in dict.fromkeys(g):
        q = np.flatnonzero(g == k)
        print("  ", k, " ".join(f"{o['wl'][i]:.2f}:{1e6*(o['depth'][i]-m[i]-om[i]):+.0f}({r[i]:+.1f})" for i in q))
