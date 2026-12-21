"""4-integration bins of the white-light ratios paper/ours, paper/E, mast/ours, E/ours (ppm, each normalised to its
median over integrations 0-29), with the transit shape and the exoTEDRF reset-artifact rows (rows masked by
utils.mask_reset_artifact: [max_int - (jj+2), max_int - jj), max_int 62 NRS1 / 58 NRS2, jj 1-indexed) and the
box rows of column 1200. usage: ratio_bins.py DET"""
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
dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz"); E = dat["spec"][:, cols].sum(1); ypos = dat["ypos"]
ours, mast, th = ser[:, 1], ser[:, 2], ser[:, 3]
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p)
def R(a, b):
    r = a / b
    return (r / np.nanmedian(r[:30]) - 1) * 1e6
rs = dict(paper_ours=R(th, ours), paper_E=R(th, E), mast_ours=R(mast, ours), E_ours=R(E, ours))
mx = 62 if DET == "nrs1" else 58
yb = ypos[1200]
print(f"{DET}: box rows at x=1200: {np.ceil(yb - 4):.0f}..{np.floor(yb + 4) - 1:.0f} (+ partial)")
print(" ints     transit%  artifact_rows   " + "  ".join(f"{k:>10s}" for k in rs))
for s in range(0, n, 4):
    i = np.arange(s, min(s + 4, n))
    jj = i + 1
    rows = [f"{max(mx - (j + 2), 0)}-{max(mx - j, 0) - 1}" for j in jj[[0, -1]] if mx - j > 0]
    print(f"{s:3d}-{i[-1]:3d}   {(1 - tm[i].mean()) / (1 - tm.min()) * 100:5.0f}    {('..'.join(rows) if rows else '-'):>12s}   " +
          "  ".join(f"{np.nanmean(v[i]):+10.0f}" for v in rs.values()))
