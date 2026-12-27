"""Do the paper's bins hold other detector columns than ours? The replica's extracted columns rebinned with the wavelengths shifted by a few columns, with and without our masked columns, and fitted again. shift.py ARM"""
import glob, json, sys
ROOT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/" + sys.argv[1]
sys.path.insert(0, ROOT + "/code/reduction_pipeline")
import compare, least_squares_fit, reduce  # noqa: F401
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import h5py, lib as L, numpy as np
v = L.our_visit("LTT9779b", "nrs2"); n = len(v["time"]); k = np.arange(n)
out = (k < 147) | (k > 1665) | np.isin(k, [856, 857])
h = h5py.File(glob.glob(ROOT + "/data/inhouse_reductions/LTT9779b/nrs2/Stage3/**/*SpecData.h5", recursive=True)[-1], "r")
wv, x = h["wave_1d"][()], h["x"][()].astype(int); F = h["optspec"][()].astype(float); m = h["optmask"][()].astype(bool) | np.logical_not(np.isfinite(F))
med = np.nanmedian(np.where(m, np.nan, F), 0); F = np.where(m, med[None], F)
import re
T = [open(f).read() for f in (ROOT + "/log_4.txt",)]; g = re.search(r"static-flag rule masks \d+ columns[^\[]*(\[[^\]]*\])", T[0]); mask = set(json.loads(g.group(1))) if g else {160,161,162,357,358,359,369,370,371,662,663,664,710,711,712,713,714,873,874,875,916,917,918,1109,1110,1111,1611,1612,1613,1614,1615,1647,1648,1649,1974,1975,1976,2013,2014,2015,2016,2017,2037,2038,2039}; print("own list" if g else "list of the one-segment run")
pub, ep, w = v["d_pub"], v["e_pub"], v["wave"]
print("bins", len(w), "first", v["lo"][0], v["hi"][0], "median width in columns", np.median((v["hi"] - v["lo"]) / np.median(np.diff(wv))).round(1), "gaps", np.abs(v["lo"][1:] - v["hi"][:-1]).max())
def run(shift, usemask, lo=v["lo"], hi=v["hi"]):
    ww = np.interp(np.arange(len(wv)) + shift, np.arange(len(wv)), wv)
    ok = np.isfinite(med) & (med > 0)
    if usemask: ok &= np.logical_not(np.isin(x, list(mask)))
    B = np.array([F[:, (ww >= a) & (ww < b) & ok].sum(1) for a, b in zip(lo, hi)])
    r = B / np.median(B, 1)[:, None]; q = np.array([np.median(r[:, max(0, j - 15):j + 16], 1) for j in range(n)]).T
    s = 1.4826 * np.median(abs(r - q), 1)[:, None]
    d, e = L.fit_all(v["time"], B, np.sqrt(abs(B)), (abs(r - q) > 7 * s) | out[None], v["orbit"], v["ld"])[:2]
    y = (d - pub) * 1e6; p, C = np.polyfit(w, y, 1, w=1e-6 / np.hypot(e, ep), cov=True)
    print(f"shift {shift:+5.1f} columns, {'our masked columns out' if usemask else 'every column kept   '}: slope {p[0]:+6.1f} +- {C[0,0]**.5:4.1f} ({abs(p[0])/C[0,0]**.5:.2f}), rms about line {(y-np.polyval(p,w)).std():5.1f}, mean {y.mean():+6.1f}, corr {np.corrcoef(d,pub)[0,1]:.3f}", flush=True)
    return d
for um in (True, False):
    for s in (-6, -4, -3, -2, -1, 0, 1, 2, 3, 4, 6): run(s, um)
