"""Verdict table. Metrics are recomputed from the *_depths.csv files on the bins the retrieval fits (wave_low match
with the vulcan-retrieval copy of the spectrum), against production per-bin sigma. Criterion (units of the median
production per-bin error sigma_med, after removing the weighted offset): slope_band = |slope| * band width,
|curvature at band edge|, |window contrast| (0.3 um windows) and rms over bins, each < 0.3; median error change < 10 %."""
import numpy as np
import pandas as pd
import rob

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 500)
TH, ETH = 0.3, 10.0
R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey"
MAP = {"WASP-39b": "w39b", "HD209458b": "hd209b", "HD189733b": "hd189b", "WASP-80b": "wasp80b", "WASP-107b": "w107b", "GJ3470b": "gj3470b"}
TARGETS = ["WASP-39b_F322W2", "HD209458b_F322W2", "HD209458b_F444W", "HD189733b_F322W2", "HD189733b_F444W", "WASP-80b_F322W2",
           "WASP-80b_F444W", "WASP-107b_F322W2", "WASP-107b_F444W", "GJ3470b_F322W2", "GJ3470b_F444W"]
RUNS = {"HD189733b_F322W2": ["_r1fix", ""], "HD189733b_F444W": ["", "_r1fix"]}  # first = primary
LDFREE = ["ld_free", "ld_prior0.1", "ld_prior0.03"]
BASEFORM = ["base_quad", "base_ramp", "base_noramp", "base_quad_noramp"]
BANDS = {"F444W": [(3.9, 4.6)], "F322W2": [(3.1, 3.6), (2.7, 3.1)]}
STAGGER_MAX = 250.0


def metrics_run(T, suf, sub):
    dep = pd.read_csv(f"out/{T}{suf}_depths.csv")
    met = pd.read_csv(f"out/{T}{suf}_metrics.csv").set_index("alternative")
    wave = dep.wavelength_um.to_numpy()[sub]
    sig = dep.prod_err_ppm.to_numpy()[sub]
    filt = T.split("_")[1]
    rows = []
    for a in met.index:
        delta = (dep[f"{a}_ppm"] - dep["base_lsq_ppm"]).to_numpy()[sub]
        q = rob.shape_metrics(wave, delta, sig, BANDS[filt])
        r = float(np.median(dep[f"{a}_err_ppm"].to_numpy()[sub]) / np.median(dep["base_lsq_err_ppm"].to_numpy()[sub]))
        q.update(alternative=a, err_change_pct=100 * (r - 1), counted=met.loc[a, "counted"], n_at_bound=met.loc[a, "n_at_bound"],
                 frac_pref_bic=met.loc[a].get("frac_pref_bic", np.nan), white_dchi2=met.loc[a].get("white_dchi2_over_chi2red", np.nan))
        noise = np.sqrt(max(r**2 - 1, 0.0))
        nested = a in LDFREE or a in BASEFORM
        q["excess_slope_z"] = q["slope_z"] / noise if (nested and noise > 0.05) else np.nan
        q["excess_rms_ratio"] = q["rms_shape_sig"] / noise if (nested and noise > 0.05) else np.nan
        rows.append(q)
    m = pd.DataFrame(rows)
    m["shape_max"] = m[["slope_band_sig", "curv_band_sig", "contrast_sig"]].abs().max(axis=1).combine(m.rms_shape_sig, max)
    m["fails_shape"] = m.shape_max > TH
    m["fails_err"] = m.err_change_pct.abs() > ETH
    m["counted_bool"] = m.counted.astype(str).str.startswith("yes")
    return m, dep


out = []
for T in TARGETS:
    p = T.split("_")[0]
    f = T.split("_")[1]
    ret = pd.read_csv(f"{R}/{MAP[p]}/{f}_NRCALONG_R100.csv")
    d = rob.load_visit(T)
    sub = np.isin(np.round(d["lo"], 4), np.round(ret.wave_low.to_numpy(), 4))
    runs = {}
    for suf in RUNS.get(T, [""]):
        runs[suf], dep = metrics_run(T, suf, sub)
    prim = RUNS.get(T, [""])[0]
    m = runs[prim].copy()
    if len(runs) > 1:  # a flag counts only if it appears in both runs
        o = runs[[s for s in runs if s != prim][0]].set_index("alternative")
        m["fails_shape_other"] = m.alternative.map(o.fails_shape)
        m["fails_err_other"] = m.alternative.map(o.fails_err)
        m["shape_max_other"] = m.alternative.map(o.shape_max)
        m["err_other"] = m.alternative.map(o.err_change_pct)
        m["fails_shape"] = m.fails_shape & m.fails_shape_other
        m["fails_err"] = m.fails_err & m.fails_err_other
    m["visit"] = T
    m["nbins_ret"] = int(sub.sum())
    m["nbins_all"] = len(sub)
    # coherent (not merely noisier) shape for nested alternatives
    m["coherent"] = (m.excess_slope_z.abs() > 3) | (m.excess_rms_ratio > 1.5)
    m["setaside"] = m.alternative.isin(LDFREE + BASEFORM)
    out.append(m)
    c = m[m.counted_bool]
    lit_fail = c[c.fails_shape | c.fails_err]
    verdict_lit = "ROBUST" if lit_fail.empty else "SENSITIVE"
    keep = c[np.logical_not(c.setaside)]
    b_fail = keep[keep.fails_shape | keep.fails_err]
    coh = c[c.setaside & c.coherent & c.fails_shape]
    print(f"\n=== {T}: {m.nbins_ret.iloc[0]}/{m.nbins_all.iloc[0]} bins fitted, sigma_med {m.sig_med_ppm.iloc[0]:.1f} ppm; literal verdict {verdict_lit}")
    print("  literal fails:", ", ".join(f"{r.alternative}[sh {r.shape_max:.2f}, err {r.err_change_pct:+.0f}%]" for r in lit_fail.itertuples()))
    print(f"  after setting aside LD-free/prior and baseline-form: {'ROBUST' if b_fail.empty else 'SENSITIVE'}:",
          ", ".join(f"{r.alternative}[slope {r.slope_band_sig:+.2f} (z {r.slope_z:+.1f}), curv {r.curv_band_sig:+.2f}, contr {r.contrast_sig:+.2f}@{r.contrast_center_um:.2f}, rms {r.rms_shape_sig:.2f}, err {r.err_change_pct:+.0f}%]" for r in b_fail.itertuples()))
    print("  set-aside alternatives that are coherent shape (not just noise):",
          ", ".join(f"{r.alternative}[slope {r.slope_band_sig:+.2f}, z_exc {r.excess_slope_z:+.1f}, rms_ratio {r.excess_rms_ratio:.2f}, err {r.err_change_pct:+.0f}%]" for r in coh.itertuples()) or "none")
    top = keep.loc[keep.shape_max.idxmax()]
    print(f"  largest non-set-aside shape change: {top.alternative} slope {top.slope_band_sig:+.2f}, curv {top.curv_band_sig:+.2f}, contrast {top.contrast_sig:+.2f}@{top.contrast_center_um:.2f}, rms {top.rms_shape_sig:.2f}")
    # retrieval-bin delta CSV, four columns
    dl = pd.read_csv(f"out/{T}{prim}_delta.csv")
    wl = dl.wavelength_um.to_numpy()
    keepw = np.isin(np.round(wl, 4), np.round(d["wave"][sub], 4))
    dl.to_csv(f"final/{T}_delta_allbins.csv", index=False)
    dl[keepw].to_csv(f"final/{T}_delta_retrievalbins.csv", index=False)
A = pd.concat(out)
A.to_csv("final/ALL_metrics_retrievalbins.csv", index=False)
