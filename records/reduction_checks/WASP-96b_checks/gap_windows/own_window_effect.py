"""Each curve's own white depth (measure.fit) with window A (reset-artifact crossing), B (140-151) or both dropped,
minus its depth with nothing dropped: how much each window moves each curve's depth.  usage: own_window_effect.py DET"""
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
curves = dict(ours=ser[:, 1], mast=ser[:, 2], E=E, paper=ser[:, 3])
Aset = list(range(38, 54)) if DET == "nrs1" else list(range(26, 54))
Bset = list(range(140, 152))
for nm, c in curves.items():
    bad = ~np.isfinite(c)
    d0 = M.fit(t, c, bad, u)
    out = f"{DET} {nm:6s} depth {d0:8.1f}"
    for lab, S in (("A", Aset), ("B", Bset), ("A+B", Aset + Bset)):
        mk = bad.copy(); mk[S] = True
        out += f" | drop {lab} {M.fit(t, c, mk, u) - d0:+6.1f}"
    print(out)
