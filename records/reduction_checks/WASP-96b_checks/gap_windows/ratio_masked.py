"""Transit-shaped term of the ratio paper/curve (c0 + c1 t + A (1-transit)/(1-min), least squares, error from the
residual scatter; A < 0 = curve deeper than paper) with integration windows dropped:
A = reset-artifact crossing (NRS1 38-53, NRS2 26-53, from patch_test.py), B = 140-151, and both; plus the mean
ratio residual (ppm) in A and in B from the fit that drops them.  usage: ratio_masked.py DET"""
import glob, json, sys, h5py
import numpy as np
import batman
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
ser = np.loadtxt(P + f"/scratch/wasp96b_depth/out/white_series_{DET}.txt"); t = ser[:, 0]; n = len(t)
E = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["spec"][:, cols].sum(1)
curves = dict(ours=ser[:, 1], mast=ser[:, 2], E=E)
th = ser[:, 3]
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p); tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / (1 - tm.min())]).T
Aset = list(range(38, 54)) if DET == "nrs1" else list(range(26, 54))
Bset = list(range(140, 152))
def fitA(curve, drop):
    r = th / curve; r = r / np.nanmedian(r)
    k = np.isfinite(r); k[0] = False; k[drop] = False
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None); res = r - X @ c
    cov = np.linalg.inv(X[k].T @ X[k]) * np.nanvar(res[k], ddof=3)
    return c[2] * 1e6, np.sqrt(cov[2, 2]) * 1e6, np.nanmean(res[Aset]) * 1e6, np.nanmean(res[Bset]) * 1e6, np.nanstd(res[k]) * 1e6
for nm, c in curves.items():
    out = f"{DET} paper/{nm:4s}"
    for lab, drop in (("none", []), ("A", Aset), ("B", Bset), ("A+B", Aset + Bset)):
        a, ea, rA, rB, rms = fitA(c, drop)
        out += f" | drop {lab}: {a:+6.1f}+-{ea:4.1f}"
        if lab == "A+B":
            out += f" (resid in A {rA:+.0f}, in B {rB:+.0f}, rms {rms:.0f}; A 1-sigma of a {len(Aset)}-mean {rms/np.sqrt(len(Aset)):.0f}, B {rms/np.sqrt(len(Bset)):.0f})"
    print(out)
