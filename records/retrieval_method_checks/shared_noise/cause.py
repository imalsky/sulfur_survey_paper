"""Is the F322W2 residual in the published reduction too, and does a spotted star's spectrum fit it?"""
import glob, sys
import numpy as np, pandas as pd
from scipy.stats import chi2 as X2
sys.path.insert(0, "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
import spots as S
from retrieval_framework import stellar
SN = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise"
grid = stellar.load_grid(stellar.grid_path())
def gls(y, C, A):
    Ci = np.linalg.inv(C); return y - A @ np.linalg.solve(A.T @ Ci @ A, A.T @ Ci @ y), Ci
for g in ("F322W2", "F444W"):
    z = np.load(f"{SN}/reweight/resid_{g}.npz"); y, C, A = z["y"], z["C"], z["A"]
    ls = S.bin_log_s(grid, {"wl_lo": z["lo"], "wl_hi": z["hi"]}, 4.49)
    at = lambda t: np.array([np.interp(t, grid.teff_k, c) for c in ls.T])
    for npc, a in ((0, A[:, :1]), (12, A)):
        r, Ci = gls(y, C, a); c0 = r @ Ci @ r; out = []
        for t in (3500, 3730, 4250, 4700, 5150, 5400):
            col = (1 - np.exp(at(t) - at(5052)))[:, None]
            r1, _ = gls(y, C, np.hstack([a, col])); out.append(f"{t} K {c0 - r1 @ Ci @ r1:.1f}")
        print(g, f"{npc} PCs: chi2 {c0:.1f}; drop for one spot column:", ", ".join(out))
    for f in glob.glob(f"/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/HD189733b/*{g}*.csv"):
        t = pd.read_csv(f); c = {k.lower(): k for k in t.columns}
        wv = t[c.get("wave", t.columns[0])].values; dp = t["rp/rs"].values ** 2 if "rp/rs" in t else None
        if dp is None: print("columns", list(t.columns)); continue
        r = z["r"]; k = (wv > z["lo"].min()) & (wv < z["hi"].max())
        m = np.interp(z["wl"], wv[k], dp[k]) - (np.interp(z["wl"], z["wl"], y * 0) )
        # both on our bins: published depth minus our depth, against our residual
        ours = np.interp(wv[k], z["wl"], r); mod = np.load(f"{SN}/reweight/model_{g}.npz")["mu"]
        rp = dp[k] - np.interp(wv[k], z["wl"], mod); x = wv[k] - wv[k].mean()
        rp -= np.polyval(np.polyfit(x, rp, 1), x); o = ours - np.polyval(np.polyfit(x, ours, 1), x)
        print(g, f.split("/")[-1], "bins", k.sum(), "corr of the published residual with ours %.2f; sd ours %.0f, published %.0f ppm" % (np.corrcoef(rp, o)[0, 1], o.std() * 1e6, rp.std() * 1e6))
