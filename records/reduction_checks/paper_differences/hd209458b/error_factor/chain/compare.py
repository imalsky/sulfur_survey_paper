"""Point-to-point scatter per 0.04 um bin and per column in the two software chains (same 360 integrations)."""
import glob, sys, numpy as np, h5py
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/xue_errors/chain/"
def load(l):
    z = W + l + "/spec.npz"
    f = np.load(z) if __import__("os").path.exists(z) else h5py.File(glob.glob(f"{W}{l}/Stage3/**/*SpecData.h5", recursive=True)[0]); g = lambda k: np.array(f[k])
    m = g("optmask").astype(bool) if "optmask" in f else np.zeros_like(g("optspec"), bool)
    return g("wave_1d"), np.where(m, np.nan, g("optspec")), np.where(m, np.nan, g("opterr")), np.where(m, np.nan, g("stdspec"))
def ptp(y): d = np.diff(y / np.nanmedian(y)); d = d[np.isfinite(d)]; return 1.4826 * np.median(np.abs(d - np.median(d))) / 2**.5, d.std() / 2**.5
a, b = load("new"), load("old"); print("columns", a[0].shape, b[0].shape, "masked %", 100 * np.isnan(a[1]).mean(), 100 * np.isnan(b[1]).mean())
print("flux ratio old/new", np.nanmedian(b[1]) / np.nanmedian(a[1]), "err ratio", np.nanmedian(b[2]) / np.nanmedian(a[2]))
print("  um   new_std  old_std  ratio | mad ratio | mult new, old | box-extraction ratio old/new"); R = []
for lo in np.arange(4.0, 4.96, .04):
    o = []
    for w, s, e, x in (a, b):
        k = (w >= lo) & (w < lo + .04); t = np.nanmean(s[:, k], 1); er = np.sqrt(np.nansum(e[:, k]**2, 1)) / np.isfinite(e[:, k]).sum(1)
        ok = np.abs(t / np.median(t) - 1) < 5 * ptp(t)[0]
        bx = np.nanmean(x[:, k], 1); o.append((ptp(t[ok])[1], ptp(t)[0], np.median(er / np.median(t)), ptp(bx[ok])[1]))
    n, d = o; R.append((d[0] / n[0], d[1] / n[1], n[0] / n[2], d[0] / d[2], d[3] / n[3])); print(f"{lo+.02:.2f} {n[0]*1e6:7.0f} {d[0]*1e6:7.0f}  {R[-1][0]:.3f} | {R[-1][1]:.3f} | {R[-1][2]:.2f} {R[-1][3]:.2f} | {R[-1][4]:.3f}")
R = np.array(R); print("median", np.round(np.median(R, 0), 3), "sd", np.round(R.std(0), 3))
for l, (w, s, e, x) in (("new", a), ("old", b)):
    k = (w > 3.9) & (w < 4.95); t = np.nanmean(s[:, k], 1); print("white", l, ptp(t))
