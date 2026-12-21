"""White depth from rateints/calints files summed over trace +-HW rows on our Stage 4 columns (as calints_white.py).
usage: white_from_rateints.py LABEL GLOB [skipdq]"""
import glob, json, sys
import h5py, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-96b"
label, pat = sys.argv[1], sys.argv[2]
usedq = not (len(sys.argv) > 3 and sys.argv[3] == "skipdq")
s3 = sorted(glob.glob(f"{P}/nrs1/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{P}/nrs1/Stage4_pub/*/*/S4_*LCData.h5")[0])
lo, hi = lc["lo"].min(), lc["hi"].max()
cols = x[(wave >= lo) & (wave < hi) & np.logical_not(np.isin(x, masked))]
files = sorted(glob.glob(pat))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
try:
    time = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files])
except Exception:
    time = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files])
bad = (((dq & 1) > 0).any(axis=0) if usedq else np.zeros(sci.shape[1:], bool)) | np.logical_not(np.isfinite(sci)).all(axis=0)
sci = np.where(np.isfinite(sci), sci, 0.0)
med = np.median(np.where(bad[None], 0.0, sci), axis=0)
trace = median_filter(np.argmax(med, axis=0), size=21, mode="mirror")
rel = np.arange(sci.shape[1])[:, None] - trace[None, :]
u = M.stagger_quad([lo], [hi])[0]
print(f"{label}: nfiles {len(files)} nint {sci.shape[0]} cols {cols.size} bad px {bad.sum()} usedq {usedq}")
for a, b in ((-3, 3), (-4, 4), (-5, 5), (-4, 3)):
    sel = (rel >= a) & (rel <= b) & np.logical_not(bad)
    f = np.where(sel[None], sci, 0.0).sum(axis=(1, 2))
    print(f"  rows {a:+d}..{b:+d}: white depth {M.fit(time, f, np.zeros(f.size, bool), u):.1f}  mean flux {f.mean():.5g}")
