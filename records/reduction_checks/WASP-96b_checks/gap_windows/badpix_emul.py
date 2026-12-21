"""exoTEDRF 2.5 stage2.badpixstep emulated on our exoTEDRF-like rate cube (proc_raw.py Es), PER SEGMENT as
BadPixStep runs it (segments = integrations 0-75 and 76-151), with run_stage2's time_thresh 15 (and 10 for a check):
 spatial: deep-frame pixels >= 15 sigma from their 5-pixel x-box are replaced in every integration by the box median;
 temporal: median filter of 5 integrations, its first 5 / last 5 values replaced by the median of filtered
 integrations [5:15] / [-16:-6] of the segment; pixels with |data - filt| / median|0.5(f[i-1]+f[i+1]) - f[i]| > thresh
 are replaced by filt; negatives -> 0.
Then the same 8-pixel box and fit; compares with the paper's curves (depth, transit term of the ratio, rms) and
prints the 4-integration ratio paper/variant at the segment edges.  usage: badpix_emul.py DET"""
import glob, json, sys, h5py
import numpy as np
import bottleneck as bn
import batman
from scipy.ndimage import median_filter
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
W = P + "/scratch/wasp96b_gap/out"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M
DET = sys.argv[1]; M.DET = DET
cube0 = np.load(f"{W}/raw/{DET}_Es_cube.npy").astype(np.float64)
dat = np.load(f"{W}/raw/{DET}_Es.npz"); ypos, t = dat["ypos"], dat["t"]
n, ny, nx = cube0.shape
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave = f["x"][:], f["wave_1d"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0]); lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked); cols = x[sel]
u = M.stagger_quad([lo], [hi])[0]
ser = np.loadtxt(P + f"/scratch/wasp96b_depth/out/white_series_{DET}.txt")
f_th, f_ours = ser[:, 3], ser[:, 1]
z = np.zeros(n, bool)
p = batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p); tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / (1 - tm.min())]).T
def ratio(a, b):
    r = a / b; r = r / np.median(r); k = np.ones(n, bool); k[0] = False
    c, *_ = np.linalg.lstsq(X[k], r[k], rcond=None); res = r[k] - X[k] @ c
    cov = np.linalg.inv(X[k].T @ X[k]) * res.var(ddof=3)
    return c[2] * 1e6, np.sqrt(cov[2, 2]) * 1e6, res.std() * 1e6
eu = np.minimum(ypos + 4, ny); el = np.maximum(ypos - 4, 0)
upw = np.floor(eu).astype(int); loww = np.ceil(el).astype(int)
def white(c, colset=cols):
    tot = np.zeros(n)
    for xx in colset:
        tot += c[:, loww[xx]:upw[xx], xx].sum(1) + (eu[xx] % 1) * c[:, upw[xx], xx] + (1 - el[xx] % 1) * c[:, loww[xx] - 1, xx]
    return tot
def spatial(cube):
    oot = np.r_[0:60, 145:152]
    deep = np.median(cube[oot], 0)
    bm = median_filter(deep, size=(1, 5)); bs = np.sqrt(median_filter((deep - bm) ** 2, size=(1, 5)))
    bad = np.abs(deep - bm) >= 15 * np.maximum(bs, 1e-6)
    out = cube.copy()
    for i in range(n):
        rep = median_filter(cube[i], size=(1, 5)); out[i][bad] = rep[bad]
    return out
def temporal(cube, thresh, segs=((0, 76), (76, 152)), edges=True):
    out = cube.copy(); nflag = []
    for a, b in segs:
        s = out[a:b]
        filt = median_filter(s, (5, 1, 1))
        if edges:
            filt[:5] = np.median(filt[5:15], axis=0)
            filt[-5:] = np.median(filt[-16:-6], axis=0)
        sd = bn.nanmedian(np.abs(0.5 * (s[0:-2] + s[2:]) - s[1:-1]), axis=0)
        sd = np.where(sd == 0, np.nanmedian(sd), sd)
        ii = np.abs(s - filt) / sd > thresh
        s[ii] = filt[ii]
        nflag.append(ii.sum((1, 2)))
        out[a:b] = s
    out[out < 0] = 0
    return out, np.concatenate(nflag)
d_th = M.fit(t, f_th, z, u)
apmask = np.zeros((ny, nx), bool)
for xx in cols:
    apmask[loww[xx] - 1:upw[xx] + 1, xx] = True
cs = spatial(cube0)
variants = {"E (no badpix)": (cube0, None), "E + spatial": (cs, None)}
for th in (15, 10):
    c, nf = temporal(cs, th)
    variants[f"E + spatial + temporal{th} per segment"] = (c, nf)
c, nf = temporal(cs, 15, segs=((0, 152),))
variants["E + spatial + temporal15 whole TSO"] = (c, nf)
c, nf = temporal(cs, 15, edges=False)
variants["E + spatial + temporal15 per segment, no edge rule"] = (c, nf)
print(f"{DET} paper white {d_th:.1f}")
for name, (c, nf) in variants.items():
    wv = white(c); d = M.fit(t, wv, z, u); A = ratio(wv, f_th)
    line = f"{DET} {name:52s} white {d:8.1f}  -paper {d - d_th:+7.1f} | ratio/paper transit {A[0]:+7.1f} +- {A[1]:5.1f}, rms {A[2]:6.1f}"
    if nf is not None:
        r = (f_th / wv); r = (r / np.median(r[:30]) - 1) * 1e6
        line += " | paper/var at ints 71-75 %+.0f, 147-151 %+.0f, 40-51 %+.0f" % (r[71:76].mean(), r[147:152].mean(), r[40:52].mean())
        print(line)
        # flagged pixels inside the extraction aperture, per integration, near the segment edges
        print("      frame replacements per int: 0-4 %s | 70-75 %s | 76-80 %s | 146-151 %s" % (
            nf[0:5], nf[70:76], nf[76:81], nf[146:152]))
    else:
        print(line)
