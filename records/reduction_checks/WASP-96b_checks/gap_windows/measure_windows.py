"""For proc_raw.py variants: white depth minus the paper's, the transit term of paper/variant with nothing dropped and
with windows A (reset-artifact crossing) and B (140-151) dropped, the residual of paper/variant in A and B, and the
mean of variant/E (ppm, normalised on integrations 0-29) in A and B (does the variant itself change there?).
usage: measure_windows.py DET NAME [NAME ...]"""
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
th = ser[:, 3]; z = np.zeros(n, bool); d_th = M.fit(t, th, z, u)
E = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["spec"][:, cols].sum(1)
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
for name in sys.argv[2:]:
    dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_{name}.npz")
    f = dat["spec"][:, cols].sum(1)
    d = M.fit(t, f, z, u)
    a0 = fitA(f, []); a1 = fitA(f, Aset + Bset)
    rv = f / E; rv = (rv / np.median(rv[:30]) - 1) * 1e6
    print(f"{DET} {name:6s} white {d:8.1f} -paper {d - d_th:+7.1f} | paper/var transit {a0[0]:+6.1f}+-{a0[1]:4.1f} rms {a0[4]:5.1f};"
          f" drop A+B {a1[0]:+6.1f}+-{a1[1]:4.1f}; paper/var resid A {a1[2]:+5.0f} B {a1[3]:+5.0f} | var/E in A {rv[Aset].mean():+5.0f} B {rv[Bset].mean():+5.0f}  [{str(dat['variant'])}]")
