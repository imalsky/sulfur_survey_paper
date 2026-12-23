"""Which weighting of our NRS2 per-bin light curves (published grid, 65 bins, e per column) reproduces the figure's
white curve? Fits fig(t) * S(t) = sum_i w_i F_i(t) + b, with S(t) = c0 + c1 t absorbed by fitting the shape:
fig(t) ~ (sum_i w_i F_i(t) + b) / N(t) where N is a linear trend; solved as a linear problem in (w, b, b*t-like
terms) by fitting fig(t)*(1 + k t) ... kept simple: both sides divided by their out-of-transit linear trend.
Cases: (1) w_i = column counts (our white), b free; (2) w_i >= 0 free (NNLS), b = 0; (3) w_i >= 0 free, b free.
For each: rms of the residual against the figure, the implied white depth change, residual corr with fig."""
import sys
import h5py
import numpy as np
from scipy.optimize import nnls
sys.argv = ["x", "nrs2", "1", "40"]
g = {}
exec(open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hp1b_nrs2/r9/wl_compare.py").read().split("log = open")[0], g)
fl = g["fl"]
lcf = fl.lcfile("nrs2")
with h5py.File(lcf) as h:
    D = np.array(h["data"]); M = np.array(h["mask"]).astype(bool); t = np.array(h["time"])
    lo = np.array(h["wave_low"]); hi = np.array(h["wave_hi"]); FW = np.array(h["flux_white"])
D = np.where(M, np.nan, D)
j, ok = g["match"](t)
keep = ok & np.all(np.isfinite(D[:, j]), axis=0)
T, A = g["tf"][keep], g["ff"][keep]
X = D[:, j[keep]].T  # (nint, nbin)
oot = np.abs(T - fl.OURS_NRS2["t0"]) > 0.07
def detr(y):
    c = np.polyfit(T[oot] - T.mean(), y[oot], 1)
    return y / np.polyval(c, T - T.mean())
a = detr(A)
edges_cols = np.array([((g_w := 0)) for _ in lo])
# column counts per bin from Stage 3 wavelengths
with h5py.File(lcf.replace("Stage4_pub", "Stage3").split("/S4_")[0].replace("Stage3", "Stage3") if False else
               "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/nrs2/Stage3/S3_2026-12-18_hatp1b_nrs2_run1/ap4_bg8/S3_hatp1b_nrs2_ap4_bg8_SpecData.h5") as h:
    w1 = np.array(h["wave_1d"])
ncol = np.array([((w1 >= lo[i]) & (w1 < hi[i])).sum() for i in range(len(lo))])
def depth(y):
    v = fl.Fitter({"t": T, "flux": y[None, :], "err": np.full((1, len(T)), 2e-4)}, 0, g["U"], orbit=fl.OURS_NRS2).fit()
    return v["rp"] ** 2 * 1e6
def report(name, model):
    m = detr(model)
    r = a - m
    dA, dM = depth(A), depth(model)
    ra = a - detr(g["fit"](T, A)[1]); rm = m - detr(g["fit"](T, model)[1])
    print(f"{name}: rms(fig - model) {np.std(r)*1e6:.1f} ppm; model white depth {dM:.1f} (fig {dA:.1f}); "
          f"resid corr {np.corrcoef(ra, rm)[0,1]:.3f}")
base = X @ ncol
report("our white (column counts), b=0", base)
# (1) column counts + additive b: model = base + b ; solve b by 1-D search on rms
bs = np.linspace(-0.03, 0.03, 121) * base.mean()
rms = [np.std(a - detr(base + b)) for b in bs]
b1 = bs[int(np.argmin(rms))]
report(f"column counts + additive b = {b1/base.mean()*100:+.2f}% of white ({b1/ncol.sum():.0f} e per column)", base + b1)
# (2) free non-negative weights per bin, normalised fluxes: in-transit shape only matters, so fit a = sum w_i x_i
Xn = np.column_stack([detr(X[:, i]) for i in range(X.shape[1])]) * (X.mean(0) * ncol)
w2, _ = nnls(Xn, a * (X.mean(0) * ncol).sum())
report("free weights >= 0 (NNLS), b=0", X @ (w2 * ncol) if False else Xn @ w2)
top = np.argsort(-w2)[:8]
print("  largest NNLS weights (bin wave, weight / column-count weight):",
      ", ".join(f"{0.5*(lo[i]+hi[i]):.3f}:{w2[i]/ (w2.sum()/len(w2)):.2f}" for i in top), f"; nonzero {np.sum(w2>0)}/{len(w2)}")
# (3) NNLS with a constant column
Xb = np.column_stack([Xn, np.ones(len(T)) * Xn.mean()])
w3, _ = nnls(Xb, a * (X.mean(0) * ncol).sum())
report(f"free weights >= 0 + additive (b share {w3[-1]*Xn.mean()/ (Xb@w3).mean()*100:.2f}%)", Xb @ w3)
