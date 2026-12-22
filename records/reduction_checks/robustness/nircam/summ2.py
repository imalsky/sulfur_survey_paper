import numpy as np
import pandas as pd
import rob

pd.set_option("display.width", 250)
pd.set_option("display.max_rows", 500)
TH = 0.3
ETH = 10.0
PRIMARY = {"HD189733b_F322W2": "_r1fix"}  # ramp rate fixed at the production per-channel median: LSQ base matches production best
targets = ["WASP-39b_F322W2", "HD209458b_F322W2", "HD209458b_F444W", "HD189733b_F322W2", "HD189733b_F444W", "WASP-80b_F322W2",
           "WASP-80b_F444W", "WASP-107b_F322W2", "WASP-107b_F444W", "GJ3470b_F322W2", "GJ3470b_F444W"]
LDFREE = ["ld_free", "ld_prior0.1"]
allrows = []
for T in targets:
    suf = PRIMARY.get(T, "")
    m = pd.read_csv(f"out/{T}{suf}_metrics.csv")
    dl = pd.read_csv(f"out/{T}{suf}_delta.csv")
    dep = pd.read_csv(f"out/{T}{suf}_depths.csv")
    dl.to_csv(f"final/{T}_delta.csv", index=False)  # wavelength_um, delta_ppm, err_ppm, alternative
    d = rob.load_visit(T)
    wave = d["wave"]
    rs, ss = [], []
    for a in m.alternative:
        delta = (dep[f"{a}_ppm"] - dep["base_lsq_ppm"]).to_numpy()
        q = rob.shape_metrics(wave, delta, dep[f"{a}_err_ppm"].to_numpy())
        rs.append(q["rms_shape_sig"])
        ss.append(q["slope_band_sig"])
    m["rms_shape_sigalt"] = rs
    m["slope_band_sigalt"] = ss
    m["shape_max"] = m[["slope_band_sig", "curv_band_sig", "contrast_sig"]].abs().max(axis=1).combine(m.rms_shape_sig, max)
    m["fails_shape"] = m.shape_max > TH
    m["fails_err"] = m.err_change_pct.abs() > ETH
    m["counted_bool"] = m.counted.astype(str).str.startswith("yes")
    m["disfavoured"] = False
    if "white_dchi2_over_chi2red" in m:
        m.loc[m.alternative == "orbit_lit", "disfavoured"] = m.white_dchi2_over_chi2red > 25
    isb = m.alternative.str.startswith("base_") & (m.frac_pref_bic < 0.5)
    m.loc[isb, "disfavoured"] = True
    m["run"] = suf or "free"
    allrows.append(m)
    c = m[m.counted_bool]
    top = c.loc[c.shape_max.idxmax()]
    nofree = c[np.logical_not(c.alternative.isin(LDFREE))]
    topnf = nofree.loc[nofree.shape_max.idxmax()]
    print(f"\n=== {T} (run {suf or 'free'}) sigma_med {m.sig_med_ppm.iloc[0]:.1f} ppm; {len(m)} alts, counted {len(c)}")
    print(" shape fails:", ", ".join(f"{r.alternative}[{r.shape_max:.2f}{'*' if r.disfavoured else ''}]" for r in c[c.fails_shape].itertuples()) or "none")
    print(" error fails:", ", ".join(f"{r.alternative}[{r.err_change_pct:+.0f}%{'*' if r.disfavoured else ''}]" for r in c[c.fails_err].itertuples()) or "none")
    print(f" top shape: {top.alternative} slope {top.slope_band_sig:+.2f} curv {top.curv_band_sig:+.2f} contr {top.contrast_sig:+.2f}@{top.contrast_center_um:.2f} rms {top.rms_shape_sig:.2f}; excluding LD free/prior: {topnf.alternative} {topnf.shape_max:.2f}")
    keep = c[np.logical_not(c.disfavoured) & np.logical_not(c.alternative.isin(LDFREE))]
    print(" after dropping data-disfavoured (*) and LD free/prior: shape fails:",
          ", ".join(f"{r.alternative}[{r.shape_max:.2f}]" for r in keep[keep.fails_shape].itertuples()) or "none", "| err fails:",
          ", ".join(f"{r.alternative}[{r.err_change_pct:+.0f}%]" for r in keep[keep.fails_err].itertuples()) or "none")
A = pd.concat(allrows)
A.to_csv("final/ALL_metrics_primary.csv", index=False)
