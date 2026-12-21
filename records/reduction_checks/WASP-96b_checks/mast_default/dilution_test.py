"""MAST default rateints (jwst 3.0.0): how does the white depth change if some pixels are replaced by a time-constant value?
(a) DQ-flagged pixels (any integration) replaced by their median over time (b) every pixel flagged DO_NOT_USE in an integration replaced by time-median
and the flux fraction those pixels carry. usage: dilution_test.py DET"""
import glob, json, sys, h5py, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"; D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
cols = x[(wave >= lo) & (wave < hi) & ~np.isin(x, masked)]
files = sorted(glob.glob(P + f"/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files]).astype("<f8")
u = M.stagger_quad([lo], [hi])[0]
flag = (dq & 1) > 0
nanpx = ~np.isfinite(sci)
anyflag = flag.any(0) | nanpx.any(0)
sci0 = np.where(np.isfinite(sci), sci, 0.0)
med = np.median(np.where(flag | nanpx, np.nan, sci).copy(), axis=0) if False else np.nanmedian(np.where(flag | nanpx, np.nan, sci), axis=0)
med = np.where(np.isfinite(med), med, 0.0)
tr = median_filter(np.argmax(np.median(np.where(anyflag[None], 0, sci0), 0), axis=0), size=21, mode="mirror")
rel = np.arange(sci.shape[1])[:, None] - tr[None, :]
ap = np.abs(rel) <= 4
def depth(arr): return M.fit(t, arr.sum(axis=(1, 2)), np.zeros(len(t), bool), u)
base = np.where(anyflag[None] | flag | nanpx, 0, sci0) * ap[None]
print(DET, "baseline (flagged pixels dropped in all ints):", round(depth(base), 1))
fr_any = (np.where(anyflag, med, 0) * ap).sum() / (np.where(ap, np.where(anyflag, 0, med), 0).sum() + 1e-9)
print(f"  pixels flagged in any int inside aperture: {(anyflag&ap).sum()} of {ap.sum()}; their share of median flux {fr_any*100:.2f} %")
# (a) always-flagged-in-any pixels replaced by constant median
a = np.where(anyflag[None], med[None], sci0) * ap[None]
print("  (a) flagged pixels -> time-constant median:", round(depth(a), 1))
# (b) per-integration flags only
b = np.where(flag | nanpx, med[None], sci0) * ap[None]
print("  (b) per-integration flagged -> time-constant median:", round(depth(b), 1))
# (c) no dq exclusion at all
c = sci0 * ap[None]
print("  (c) no exclusion:", round(depth(c), 1))
