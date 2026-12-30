"""WASP-39b G395H: our current science R100 spectrum against every other published reduction of the same visit on disk (NASA Archive tables),
binned onto our bins by inverse-variance mean of the published bins whose centres fall inside ours."""
import numpy as np, pandas as pd, sys
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
def tbl(f):
    rows = [l.split() for l in open(P + f"records/published_spectra/raw/WASP-39b/WASP_39_b_3.11466_{f}.tbl") if l.strip() and l[0] not in "\\|"]
    return np.array([float(r[0]) for r in rows]), np.array([float(r[2]) for r in rows]) / 100, np.array([float(r[3]) for r in rows]) / 100
def run(det, f, label):
    ours = pd.read_csv(P + f"data/inhouse_reductions/WASP-39b/spectrum/G395H_{det.upper()}_R100.csv", index_col=0)
    w, d, e = tbl(f)
    do = ours["rp/rs"] ** 2; eo = 2 * ours["rp/rs"] * 0.5 * (ours["rp/rs_err_low"] + ours["rp/rs_err_hih"])
    D, E, W, K = [], [], [], []
    for i, r in ours.iterrows():
        m = (w >= r["wave_low"]) & (w < r["wave_hig"])
        if m.sum() < 1 or (m.sum() < 2 and f.startswith("5502")==False and (r["wave_hig"]-r["wave_low"]) > 0.03 and m.sum()<1): continue
        ww = 1 / e[m] ** 2; D.append((d[m] * ww).sum() / ww.sum()); E.append(1 / np.sqrt(ww.sum())); W.append(r["wave"]); K.append(i)
    D, E, W = map(np.array, (D, E, W)); do_, eo_ = do.loc[K].values, eo.loc[K].values
    if len(W) < 6: print(f"{det} {label}: only {len(W)} bins"); return
    sig = np.hypot(eo_, E); wt = 1 / sig ** 2; off = (wt * (do_ - D)).sum() / wt.sum(); diff = do_ - off - D
    x = W - W.mean(); coef, cov = np.polyfit(x, diff, 1, w=1 / sig, cov="unscaled"); chi = np.sum(((diff - np.polyval(coef, x)) / sig) ** 2) / (len(W) - 2)
    print(f"{det} {label:34s} n{len(W):3d} offset {off*1e6:+7.1f}  slope {coef[0]*1e6:+7.1f} +- {np.sqrt(cov[0,0]*chi)*1e6:5.1f} ({abs(coef[0])/np.sqrt(cov[0,0]*chi):.1f})  med|r| {np.median(np.abs(diff/sig)):.2f}  err ratio {np.median(eo_/E):.2f}")
for det, carter in (("nrs1", "5502_4"), ("nrs2", "5502_5")):
    for f, lab in ((carter, "Carter 2024 (pass-bar ref)"), ("5077_1", "Alderson 2022 (G395H)"), ("4988_1", "ERS 2022 table 1"), ("4988_2", "ERS 2022 table 2"), ("4988_3", "ERS 2022 table 3"), ("4988_4", "ERS 2022 table 4")):
        run(det, f, lab)
