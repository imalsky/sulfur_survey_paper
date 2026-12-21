"""Time series of white-light ratios: ours (Stage 2 calints, rows +-4), MAST default rateints (jwst 3.0.0), the paper's exoTEDRF box flux.
Reports transit-shaped term of each ratio and 12-bin residual series."""
import glob, json, sys
import batman, h5py, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1] if len(sys.argv)>1 else "nrs1"
M.DET = DET
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0])
lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & np.logical_not(np.isin(x, masked))
cols = x[sel]
def white(files):
    sci = np.concatenate([fits.getdata(f, "SCI") for f in files])[:, :, cols].astype(float)
    dq = np.concatenate([fits.getdata(f, "DQ") for f in files])[:, :, cols]
    t = np.concatenate([fits.getdata(f, "INT_TIMES")["int_mid_BJD_TDB"] for f in files])
    bad = ((dq & 1) > 0).any(axis=0) | ~np.isfinite(sci).all(axis=0) & False
    sci = np.where(np.isfinite(sci), sci, 0.0)
    med = np.median(np.where(bad[None], 0, sci), axis=0)
    tr = median_filter(np.argmax(med, axis=0), size=21, mode="mirror")
    rel = np.arange(sci.shape[1])[:, None] - tr[None, :]
    m = (np.abs(rel) <= 4) & ~bad
    return t, np.where(m[None], sci, 0).sum(axis=(1, 2))
t_o = lc["time"]; f_o = np.where(lc["mask"].any(axis=0), np.nan, lc["flux"].sum(axis=0)); 
t_m0, f_m = white(sorted(glob.glob(P + "/scratch/wasp96b_depth/mast/*"+DET+"_rateints.fits")))
th = M.theirs_lc(np.array([lo]), np.array([hi]))
t_t, f_t = th["time"], th["flux"][0]
t_m=t_m0
print("times equal ours/mast/theirs:", np.abs(t_o - t_m).max() * 86400, np.abs(t_o - t_t).max() * 86400, "s", len(t_o), len(t_t))
u = M.stagger_quad([lo], [hi])[0]
for name, f in (("ours", f_o), ("mast", f_m), ("theirs", f_t)):
    print(f"{name:7s} white depth {M.fit(t_o, f, np.zeros(f.size, bool), u):.1f}")
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
t_o = np.asarray(t_o, dtype="<f8"); tm = batman.TransitModel(p, t_o).light_curve(p)
tmm = t_o - t_o.mean(); print("tm min", tm.min())
def ratio_fit(a, b, name, skip0=True):
    r = a / b; r = r / np.nanmedian(r)
    k = np.isfinite(r); k[0] = False
    X = np.vstack([np.ones_like(tmm), tmm, (1 - tm) / (1 - tm.min())]).T
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None)
    r = np.where(np.isfinite(r), r, 1.0)
    res = r - X @ c
    # transit term in ppm of flux (full depth ~ 14000)
    print(f"{name}: transit-shaped term {c[2]*1e6/ (1)* (1-tm.min()):+.0f} ppm of depth-like scaling (coef*{(1-tm.min())*1e6:.0f}); residual rms {np.nanstd(res[k])*1e6:.0f} ppm")
    nb = 12
    idx = np.array_split(np.arange(len(r)), nb)
    print("   12-bin ratio residual (after c0+c1 t+transit) ppm:", " ".join(f"{np.nanmean(res[i])*1e6:+.0f}" for i in idx))
    oot = np.where(tm > 0.99999)[0]
    oot = oot[np.isfinite(r[oot])]; cc = np.polyfit(tmm[oot], r[oot], 1)
    print("   12-bin ratio vs OOT line ppm:", " ".join(f"{np.nanmean((r-np.polyval(cc,tmm))[i])*1e6:+.0f}" for i in idx))
ratio_fit(f_o, f_m, "ours/mast")
ratio_fit(f_m, f_t, "mast/theirs")
ratio_fit(f_o, f_t, "ours/theirs")
np.savetxt(P + "/scratch/wasp96b_depth/out/white_series_"+DET+".txt", np.c_[t_o, f_o, f_m, f_t], header="bmjd ours mast theirs")
