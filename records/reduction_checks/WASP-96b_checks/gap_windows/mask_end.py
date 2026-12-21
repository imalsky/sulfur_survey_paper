"""Gap (curve minus paper, white, measure.fit: paper orbit, linear baseline) when integration ranges are dropped from
both curves: the post-egress tail, the 41-50 dip, both; and a ramp of tail cuts. Curves: ours, archive (mast), E.
usage: mask_end.py DET"""
import glob, json, sys, h5py
import numpy as np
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
cur = dict(ours=ser[:, 1], mast=ser[:, 2], E=E)
th = ser[:, 3]
def gaps(drop):
    m = np.zeros(n, bool); m[drop] = True
    dp = M.fit(t, th, m, u)
    return dp, {k: M.fit(t, c, m | ~np.isfinite(c), u) - dp for k, c in cur.items()}
for label, drop in (("none", []), ("41-50", list(range(41, 51))), ("136-151", list(range(136, 152))),
                    ("41-50 + 136-151", list(range(41, 51)) + list(range(136, 152))),
                    ("140-151", list(range(140, 152))), ("144-151", list(range(144, 152))), ("0-9", list(range(0, 10)))):
    dp, g = gaps(drop)
    print(f"{DET} drop {label:16s} paper {dp:8.1f} | gap " + " ".join(f"{k} {v:+6.1f}" for k, v in g.items()))
