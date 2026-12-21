"""Patch test: how much of the depth gap (curve minus paper) comes from the paper's flux in given integrations?
paper_patched[i] = curve[i] * k for i in S (k = median paper/curve over the other integrations), then the gap
curve - paper_patched with the same fit (measure.fit).  S sets:
  A  = integrations in which the reset-artifact rows (exoTEDRF utils.mask_reset_artifact: rows
       [m-(jj+2), m-jj), m 62 NRS1 / 58 NRS2, jj = integration+1) touch the extraction box of any used column;
  B  = the last 12 integrations (140-151);  A+B.
Controls: every block of len(S) consecutive integrations elsewhere out of transit (stepped by 4) -> distribution.
usage: patch_test.py DET"""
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
dat = np.load(P + f"/scratch/wasp96b_gap/out/raw/{DET}_E.npz"); ypos = dat["ypos"]
curves = dict(ours=ser[:, 1], mast=ser[:, 2], E=dat["spec"][:, cols].sum(1))
th = ser[:, 3]
z = np.zeros(n, bool)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p)
m = 62 if DET == "nrs1" else 58
blo, bhi = np.ceil(ypos[cols] - 4).min() - 1, np.floor(ypos[cols] + 4).max()
A = [i for i in range(n) if m - (i + 1) > 0 and (m - (i + 3)) <= bhi and (m - (i + 1) - 1) >= blo]
B = list(range(140, 152))
print(f"{DET}: box rows over used columns {blo:.0f}-{bhi:.0f}; A = ints {A[0]}-{A[-1]} ({len(A)})")
def gap(curve, S):
    pp = th.copy()
    if len(S):
        other = np.setdiff1d(np.arange(n), S)
        k = np.nanmedian(th[other] / curve[other]); pp[S] = curve[S] * k
    ok = ~np.isfinite(curve) | ~np.isfinite(pp)
    return M.fit(t, curve, ok, u) - M.fit(t, pp, ok, u)
oot = np.where(tm >= 1)[0]
for nm, c in curves.items():
    g0 = gap(c, [])
    out = f"{DET} {nm:5s} gap {g0:+6.1f}"
    for lab, S in (("A", A), ("B", B), ("A+B", A + B)):
        g = gap(c, S)
        # controls: blocks of the same length fully out of transit and disjoint from A and B
        L = len(S); ctrl = []
        for s0 in range(0, n - L + 1, 4):
            blk = list(range(s0, s0 + L)) if lab != "A+B" else list(range(s0, s0 + len(A))) + list(range(min(s0 + len(A) + 60, n - len(B)), min(s0 + len(A) + 60, n - len(B)) + len(B)))
            if all(i in oot for i in blk) and not set(blk) & set(A + B):
                ctrl.append(g0 - gap(c, blk))
        ctrl = np.array(ctrl)
        out += f" | patch {lab}: gap {g:+6.1f} (closes {g0 - g:+6.1f}; control blocks {len(ctrl)}: {ctrl.mean() if len(ctrl) else np.nan:+.1f} +- {ctrl.std() if len(ctrl) > 1 else np.nan:.1f})"
    print(out)
