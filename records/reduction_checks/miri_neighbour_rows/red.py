"""Is the MIRI excess time-correlated noise? Residual scatter in 10-60 min bins over the white expectation, and depth
error from a circular block shift of the residuals (depth regressor), per science bin ("only" arm)."""
import sys, glob
from concurrent.futures import ProcessPoolExecutor
import numpy as np, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
def job(a):
    p, ch = a; L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    L["d"] = xr.open_dataset(glob.glob(W + f"only/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage4_sci/*/*/*LCData.h5")[0])
    F = lib.Fitter(L, ch, cut); r = lib.fit_one(L, ch, cut, L["ramp"]); z = r["resid"]; s = z.std()
    dt = L["dt_s"] / 60; b = []
    for m in (10, 30, 60):
        n = max(1, int(m / dt)); k = len(z) // n; v = z[:k*n].reshape(k, n).mean(1); b.append(v.std(ddof=1) * np.sqrt(n) / s)
    F.p.rp = np.sqrt(r["depth"]); q = 1 - F.bm.light_curve(F.p); q = q / q.max()
    A = np.stack([np.ones_like(q), F.tl, -q], 1); H = np.linalg.solve(A.T @ A, A.T)[2]; n0 = np.sqrt(np.sum(H**2)) * s
    sh = [H @ np.roll(z, j) for j in range(0, len(z), max(1, int(5 / dt)))]
    return p, ch, *b, np.std(sh) / n0
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(job, [(p, c) for p in lib.VISITS for c in range(20)]))
    for p in lib.VISITS:
        x = np.array([r[2:] for r in R if r[0] == p]); print(p, "beta 10/30/60 min median", np.median(x[:, :3], 0).round(2), "| shifted-residual depth error / white: median", x[:, 3].round(2).tolist(), round(float(np.median(x[:, 3])), 2))
