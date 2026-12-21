"""(1) Systematics model: depth of ours / archive / exoTEDRF-like E / paper white curves with linear, quadratic and
linear+exponential-ramp baselines (gap vs paper under each). (2) Integrations 36-54: white flux of each curve over
its OOT linear baseline (ppm), to place the paper's 41-50 dip. usage: extra_checks.py DET"""
import glob, json, sys, h5py
import numpy as np
import batman
from scipy.optimize import least_squares
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked); cols = x[sel]
u = M.stagger_quad([lo], [hi])[0]
ser = np.loadtxt(P + f"/scratch/wasp96b_depth/out/white_series_{DET}.txt")
t = ser[:, 0]
E = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["spec"][:, cols].sum(1)
curves = dict(ours=ser[:, 1], mast=ser[:, 2], E=E, paper=ser[:, 3])
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
mdl = batman.TransitModel(p, t); tt = t - t.mean(); t0 = t - t.min()
def fit(y, kind):
    k = np.isfinite(y); y = y / np.nanmedian(y)
    def model(q):
        p.rp = q[0]; tr = mdl.light_curve(p)
        base = q[1] + q[2] * tt
        if kind == "quad": base = base + q[3] * tt**2
        if kind == "exp": base = base + q[3] * np.exp(-t0 / max(abs(q[4]), 1e-4))
        return base * tr
    q0 = [0.119, 1, 0] + ([0] if kind == "quad" else [0, 0.02] if kind == "exp" else [])
    s = least_squares(lambda q: (model(q) - y)[k], q0, xtol=1e-12, ftol=1e-12)
    return s.x[0] ** 2 * 1e6
for kind in ("lin", "quad", "exp"):
    d = {nm: fit(c, kind) for nm, c in curves.items()}
    print(f"{DET} {kind:4s} " + "  ".join(f"{nm} {v:8.1f}" for nm, v in d.items()) + "  | gap vs paper: " + " ".join(f"{nm} {d[nm] - d['paper']:+6.1f}" for nm in ("ours", "mast", "E")))
oot = (t < t.min() + 0.25 * (t.max() - t.min())) | (t > t.max() - 0.12 * (t.max() - t.min()))
print("int  " + "  ".join(f"{nm:>7s}" for nm in curves))
res = {}
for nm, c in curves.items():
    y = c / np.nanmedian(c[oot]); cc = np.polyfit(tt[oot], y[oot], 1); res[nm] = (y / np.polyval(cc, tt) - 1) * 1e6
for i in range(36, 55):
    print(f"{i:3d}  " + "  ".join(f"{res[nm][i]:+7.0f}" for nm in curves))
print("mean 41-50 minus mean 30-40 & 51-60:", "  ".join(f"{nm} {res[nm][41:51].mean() - np.r_[res[nm][30:41], res[nm][51:61]].mean():+.0f}" for nm in curves))
