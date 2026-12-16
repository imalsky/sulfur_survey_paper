"""Items 4 and 6 from the study's own tables: nearest-node error, grid spread, per-detector shape of the switch."""

import json

import numpy as np
import pandas as pd
import rv

w = np.loadtxt(rv.node_path("mps1", -0.15, 4100, 4.7), skiprows=2, usecols=0) / 1e4
print("MPS rows 9.5-21 um:", np.round(w[(w > 9.5) & (w < 21)], 3))
d = np.diff(w)
ch = np.where(np.abs(np.diff(d)) > 1e-6)[0]
print(
    "MPS step changes (um, new step):",
    [(round(float(w[i + 1]), 3), round(float(d[i + 1]), 4)) for i in ch if w[i + 1] > 0.5],
)

b = pd.read_csv(rv.PAPER / "scratch/ld_grids/bias.csv")
b = b[np.logical_not(b["mode"].str.contains("native"))]
print("\nvisit-modes in bias.csv:", b[(b.test == "stagger") & (b.truth == "mps1_tri")].shape[0])
q = b[(b.test == "mps1") & (b.truth == "mps1_tri")]
print("\nnearest-node error of MPS1 (mps1 nearest vs mps1 trilinear), study table:")
print(
    q[["planet", "mode", "mean_bias_ppm", "tilt_ppm", "max_bin_bias_ppm", "bin_err_ppm", "max_over_err"]].to_string(
        index=False
    )
)
for t, tr in [
    ("mps1", "mps1_tri"),
    ("stagger", "mps1_tri"),
    ("mps2_tri", "mps1_tri"),
    ("mps2", "mps1_tri"),
    ("kurucz_tri", "mps1_tri"),
    ("kurucz", "mps1_tri"),
    ("stagger", "mps1_at_stagger_node"),
    ("mps1", "stagger"),
    ("mps1_at_stagger_node", "mps1_tri"),
]:
    q = b[(b.test == t) & (b.truth == tr)]
    i, j, k = q.mean_bias_ppm.abs().idxmax(), q.tilt_ppm.abs().idxmax(), q.max_bin_bias_ppm.abs().idxmax()
    print(
        f"{t} vs {tr}: n {len(q)} median|mean| {q.mean_bias_ppm.abs().median():.1f} "
        f"max|mean| {q.mean_bias_ppm.abs().max():.1f} ({q.planet[i]} {q['mode'][i]}) "
        f"max|tilt| {q.tilt_ppm.abs().max():.1f} ({q.planet[j]} {q['mode'][j]}) "
        f"max|bin| {q.max_bin_bias_ppm.abs().max():.1f} ({q.planet[k]} {q['mode'][k]}); "
        f"max over err {q.max_over_err.abs().max():.2f}"
    )
q = b[(b.test == "kurucz_tri") & (b.truth == "mps1_tri")]
print("\nKurucz trilinear vs MPS1 trilinear (two 1D grids, both at the star):")
print(q[["planet", "mode", "mean_bias_ppm", "tilt_ppm", "max_bin_bias_ppm"]].to_string(index=False))

# item 6: G395H/G395M, mps1 nearest vs stagger, per detector, mean removed
bb = pd.read_csv(rv.PAPER / "scratch/ld_grids/bias_bins.csv")
g = bb[(bb.test == "mps1") & (bb.truth == "stagger") & bb["mode"].isin(["G395H", "G395M"])]
print(
    "\nG395H/G395M: change of the fixed-LD depth, MPS1 nearest minus Stagger, per detector "
    "(study bias_bins.csv, R = 100 in-house bins)"
)
rng = np.random.default_rng(1)
for (planet, mode), q in g.groupby(["planet", "mode"], sort=False):
    q = q.sort_values("wave_um")
    wv, bias = q.wave_um.to_numpy(), q.bias_ppm.to_numpy()
    gap = np.argmax(np.diff(wv)) + 1 if mode == "G395H" else len(wv)
    for det, sl in (("NRS1", slice(0, gap)), ("NRS2", slice(gap, None))):
        x, y = wv[sl], bias[sl]
        if len(x) == 0:
            continue
        sh = y - y.mean()
        slope = np.polyfit(x, y, 1)[0]
        # in-house R = 100 errors and the reference errors of the pass bar, if a same-binned file exists
        row = (
            f"  {planet:10s} {mode} {det}: n {len(x):2d} mean {y.mean():+6.1f} ppm; "
            f"shape after own mean removed: rms {sh.std():5.1f}, max |.| {np.abs(sh).max():5.1f}, "
            f"end-to-end {y[-1] - y[0]:+6.1f}, slope {slope:+6.1f} ppm/um, "
            f"bin-to-bin rms {np.diff(y).std() / np.sqrt(2):4.1f}"
        )
        f_in = rv.PAPER / f"data/inhouse_reductions/{planet.replace(' ', '')}/spectrum/{mode}_{det}_R100.csv"
        if f_in.exists():
            s = pd.read_csv(f_in)
            e = 2 * s["rp/rs"] * 0.5 * (s["rp/rs_err_low"] + s["rp/rs_err_hih"]) * 1e6
            e = e.to_numpy()
            if len(e) == len(x):
                sig = np.sqrt(2) * e  # combined sigma if the published error equals ours
                r_shift = sh / sig
                # effect on the bar statistics for Gaussian residuals of unit variance scaled by s0
                out = []
                for s0 in (0.6, 0.7):
                    z = rng.normal(0, s0, (4000, len(x)))
                    m0, m1 = np.median(np.abs(z), axis=1).mean(), np.median(np.abs(z + r_shift), axis=1).mean()
                    f0, f1 = (np.abs(z) > 2).mean(), (np.abs(z + r_shift) > 2).mean()
                    out.append(f"s0={s0}: median|r| {m0:.3f}->{m1:.3f}, frac>2 {f0:.4f}->{f1:.4f}")
                row += (
                    f"; in-house err median {np.median(e):.0f} ppm; "
                    f"max |shape|/(sqrt2 err) {np.abs(r_shift).max():.2f}, rms {r_shift.std():.2f}; " + "; ".join(out)
                )
        print(row)

print("\ncurrent pass-bar state (compare.json), G395 visits:")
for f in sorted((rv.PAPER / "data/inhouse_reductions").glob("*/compare.json")):
    j = json.loads(f.read_text())
    for det, gq in j.get("groups", {}).items():
        print(
            f"  {f.parent.name:10s} {det}: n {gq.get('n_bins')} offset {gq.get('offset_ppm', float('nan')):+7.1f} "
            f"median|r| {gq.get('median_abs_resid_sigma', float('nan')):.3f} "
            f"frac>2 {gq.get('fraction_beyond_2sigma', float('nan')):.3f} "
            f"slope {gq.get('slope_ppm_per_um')} pass {gq.get('pass')}"
        )
