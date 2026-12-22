"""WASP-96b G395H: exoTEDRF 2.3.0 Stage 3 light-curve clip (utils.sigma_clip_lightcurves(flux, window=11, thresh=3),
called at stage3.py:1109 before the full-resolution spectra are written) replayed on other reductions, the exact
repeats in the published (Zenodo) fluxes, and exclusion tests.

Curves (per detector column, the columns of measure_windows.py: our Stage 4 pub band, our masked columns removed):
  paper  Zenodo 17065171 box_spectra_fullres Flux
  ours   our Eureka! Stage 3 optspec
  E      the previous round's exoTEDRF-like from-raw rerun (out/raw/<det>_E.npz)
  mast   STScI archive rateints, exoTEDRF do_box_extraction width 8 on E's trace
  X      any extra npz given as NAME=PATH (key 'flux' or 'spec', 152 x 2048 detector columns)
Prints/logs:
  1. repeats: per column, pixels whose value equals another value of the same column; separations of the pairs.
  2. replay: white depth (prior round's fitter, paper's orbit, Stagger quadratic) of each curve, clipped and not.
  3. k: depth difference (curve - paper, ppm) from the flux-weighted column-mean ratio paper/curve, fitted as
     1 + a + b t + k s(t) with s(t) = (1 - T(t)) / rp^2, integration 0 dropped, Monte Carlo error (2000 residual
     resamplings); masks: none, repeats (the paper's repeated pixels), artifact (box pixels the reset artifact rows
     cross, exoTEDRF mask_reset_artifact geometry), both, and both shifted +25 integrations (control); and with
     whole windows A and B dropped.
  4. stacked window A and the B extrapolation for each curve (fit outside A and B, mean residual in A, in B).
usage: clip_replay.py DET [NAME=PATH ...]
"""
import glob
import json
import sys

import batman
import h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
sys.path.insert(0, P + "/scratch/par/w96_stage1/scripts")
import measure as M  # noqa: E402

DET = sys.argv[1]
M.DET = DET
extra = dict(a.split("=", 1) for a in sys.argv[2:])
rng = np.random.default_rng(1)
D = P + "/data/inhouse_reductions/WASP-96b"
s3 = sorted(glob.glob(f"{D}/{DET}/Stage3/S3_*"))[-1]
masked = json.load(open(f"{s3}/STAGE3_COMPLETE"))["masked_columns"]
with h5py.File(glob.glob(f"{s3}/*/S3_*SpecData.h5")[0]) as f:
    x, wave, optspec = f["x"][:], f["wave_1d"][:], f["optspec"][:]
lc = M.ours_lc(glob.glob(f"{D}/{DET}/Stage4_pub/*/*/S4_*LCData.h5")[0])
lo, hi = lc["lo"].min(), lc["hi"].max()
sel = (wave >= lo) & (wave < hi) & ~np.isin(x, masked)
cols = x[sel].astype(int)
u = M.stagger_quad([lo], [hi])[0]


def sigma_clip_lightcurves(flux, thresh=5, window=5):
    """exoTEDRF 2.3.0 utils.sigma_clip_lightcurves, verbatim apart from the print."""
    flux_clipped = np.copy(flux)
    flux_filt = median_filter(flux, (window, 1))
    ii = window // 2
    flux_filt[:ii] = np.median(flux_filt[ii:(ii + window)], axis=0)
    flux_filt[-ii:] = np.median(flux_filt[-(ii + 1 + window):-(ii + 1)], axis=0)
    std_dev = np.median(np.abs(0.5 * (flux[0:-2] + flux[2:]) - flux[1:-1]), axis=0)
    std_dev = np.where(std_dev == 0, np.inf, std_dev)
    scale = np.abs(flux - flux_filt) / std_dev
    ii = np.where((scale > thresh))
    flux_clipped[ii] = flux_filt[ii]
    return flux_clipped, len(ii[0])


h = fits.open(f"{P}/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
paper_full, t = h[3].data.astype(float), h[5].data.astype(float)
n = len(t)
curves = {"paper": paper_full[:, cols]}
xi = {int(v): k for k, v in enumerate(x)}
curves["ours"] = optspec[:, [xi[c] for c in cols]]
Edat = np.load(f"{P}/scratch/wasp96b_gap/out/raw/{DET}_E.npz")
curves["E"] = Edat["spec"][:, cols]
ypos = Edat["ypos"]
# archive rateints, exoTEDRF do_box_extraction width 8 on E's trace
arch = sorted(glob.glob(f"{P}/scratch/wasp96b_depth/mast/*{DET}_rateints.fits"))
cube = np.concatenate([fits.getdata(f, "SCI") for f in arch]).astype(float)
cube = np.nan_to_num(cube)
ny = cube.shape[1]
eu, el = np.minimum(ypos + 4, ny), np.maximum(ypos - 4, 0)
upw, loww = np.floor(eu).astype(int), np.ceil(el).astype(int)
ma = np.zeros((n, len(cols)))
for k, c in enumerate(cols):
    s = cube[:, loww[c]:upw[c], c].sum(1)
    if not (eu[c] >= ny - 1 or el[c] == 0):
        s = s + (eu[c] % 1) * cube[:, upw[c], c] + (1 - el[c] % 1) * cube[:, loww[c] - 1, c]
    ma[:, k] = s
curves["mast"] = ma
del cube
for name, path in extra.items():
    d = np.load(path)
    curves[name] = (d["flux"] if "flux" in d else d["spec"])[:, cols]

print(f"{DET}: {len(cols)} columns, {n} integrations")

# 1. repeats in the paper's fluxes
pc = curves["paper"]
rep = np.zeros(pc.shape, bool)
seps = []
for k in range(pc.shape[1]):
    v = pc[:, k]
    vals, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
    r = cnt[inv] > 1
    rep[:, k] = r
    for g in np.where(cnt > 1)[0]:
        idx = np.where(inv == g)[0]
        seps += list(np.diff(idx))
seps = np.array(seps)
print(f"repeats: {rep.mean() * 100:.2f}% of paper pixels; per integration (count of columns) first 8: "
      f"{rep.sum(1)[:8].tolist()} last 8: {rep.sum(1)[-8:].tolist()}")
us, uc = np.unique(seps, return_counts=True)
print("  separations of repeated pairs (integrations: count):", dict(zip(us[:12].tolist(), uc[:12].tolist())))
ints_rep = rep.sum(1)
print("  integrations with the most repeated columns:", np.argsort(ints_rep)[::-1][:15].tolist())
for name in curves:
    if name == "paper":
        continue
    c = curves[name]
    rr = np.zeros(c.shape, bool)
    for k in range(c.shape[1]):
        _, inv, cnt = np.unique(c[:, k], return_inverse=True, return_counts=True)
        rr[:, k] = cnt[inv] > 1
    print(f"  repeats in {name}: {rr.mean() * 100:.3f}%")

# replay on the paper's own curves: does the clip leave them unchanged (a fixed point)?
pcl, nclip = sigma_clip_lightcurves(paper_full, window=11, thresh=3)
print(f"  clip applied again to the paper's curves changes {np.mean(pcl[:, cols] != pc) * 100:.2f}% of pixels")


# 2. white depths, clipped and not
def white_depth(f):
    okc = np.all(np.isfinite(f), 0) & (np.median(f, 0) > 0)
    return M.fit(t, f[:, okc].sum(1), np.zeros(n, bool), u)


print("replay (white depth ppm; clip = exoTEDRF 2.3.0 sigma_clip_lightcurves window 11 thresh 3 on the columns):")
dpaper = white_depth(curves["paper"])
clipped = {}
for name, c in curves.items():
    cc, nc = sigma_clip_lightcurves(c, window=11, thresh=3)
    clipped[name] = cc
    d0, d1 = white_depth(c), white_depth(cc)
    rr = np.zeros(cc.shape, bool)
    for k in range(cc.shape[1]):
        _, inv, cnt = np.unique(cc[:, k], return_inverse=True, return_counts=True)
        rr[:, k] = cnt[inv] > 1
    print(f"  {name:6s} unclipped {d0:8.1f} (-paper {d0 - dpaper:+7.1f}) | clipped {d1:8.1f} (-paper {d1 - dpaper:+7.1f}) "
          f"| clip effect {d1 - d0:+7.1f} | clipped pixels {nc / cc.size * 100:.2f}% | repeats after clip {rr.mean() * 100:.2f}%")
    if name != "paper":
        same = np.isclose(cc, pc, rtol=0, atol=0)
        print(f"          repeated pixels of the paper that the replay also clips: "
              f"{np.mean((cc != c)[rep]) * 100:.1f}% (vs {np.mean(cc != c) * 100:.1f}% overall)")

# 3. ratio fits
p = batman.TransitParams()
p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = M.PUB_ORBIT["t0"], M.PERIOD, 0.119, M.PUB_ORBIT["a"], M.PUB_ORBIT["inc"], 0.0, 90.0
p.limb_dark, p.u = "quadratic", list(u)
tm = batman.TransitModel(p, t).light_curve(p)
tt = t - t.mean()
X = np.vstack([np.ones_like(tt), tt, (1 - tm) / p.rp ** 2]).T
Aset = np.arange(38, 54) if DET == "nrs1" else np.arange(26, 54)
Bset = np.arange(140, 152)
# artifact crossing the 8-px box (exoTEDRF mask_reset_artifact rows, 1-indexed integration jj = i + 1)
mx = 62 if DET == "nrs1" else 58
art = np.zeros((n, len(cols)), bool)
for i in range(n):
    jj = i + 1
    if jj >= mx:
        break
    r0, r1 = max(mx - (jj + 2), 0), mx - jj
    art[i] = (r1 > el[cols]) & (r0 < eu[cols])


def kfit(c, mask, drop=()):
    """depth(curve) - depth(paper) from the weighted column-mean ratio; MC error."""
    w = np.nanmedian(c, 0)
    okc = np.isfinite(w) & (w > 0)
    good = ~mask & np.isfinite(c) & (c > 0) & okc[None]
    with np.errstate(all="ignore"):
        r = (pc / np.median(pc, 0)) / (c / w)
    w = np.where(okc, w, 0)
    num = np.where(good, r * w, 0).sum(1)
    den = np.where(good, w, 0).sum(1)
    ratio = num / den
    kw = den / np.where(okc, w, 0).sum()
    ratio = ratio / np.nanmedian(ratio[kw > 0.3])
    k = kw > 0.3
    k[0] = False
    k[list(drop)] = False
    coef, *_ = np.linalg.lstsq(X[k], ratio[k], rcond=None)
    res = ratio[k] - X[k] @ coef
    ks = []
    for _ in range(2000):
        y = X[k] @ coef + rng.choice(res, size=res.size, replace=True)
        ks.append(np.linalg.lstsq(X[k], y, rcond=None)[0][2])
    return coef[2] * 1e6, np.std(ks) * 1e6, np.std(res) * 1e6, int(np.sum(kw <= 0.3))


print("k = depth(curve) - depth(paper), ppm, from the ratio paper/curve (MC error; rms; min kept weight):")
shift = np.roll(rep | art, 25, axis=0)
for name, c in curves.items():
    if name == "paper":
        continue
    out = []
    for lab, m, drop in [("none", np.zeros_like(rep), ()), ("repeats", rep, ()), ("artifact", art, ()),
                         ("rep+art", rep | art, ()), ("shift25", shift, ()),
                         ("dropA+B", np.zeros_like(rep), tuple(Aset) + tuple(Bset)),
                         ("rep+art,dropB", rep | art, tuple(Bset))]:
        kk, ke, rms, mw = kfit(c, m, drop)
        out.append(f"{lab} {kk:+6.1f}+-{ke:4.1f}" + (f" [{mw} ints <30% kept, dropped]" if mw else ""))
    print(f"  {name:6s} " + " | ".join(out))
    # the same for the replayed (clipped) curve
    out = []
    for lab, m in [("none", np.zeros_like(rep)), ("rep+art", rep | art)]:
        kk, ke, rms, mw = kfit(clipped[name], m)
        out.append(f"{lab} {kk:+6.1f}+-{ke:4.1f} rms {rms:5.0f}")
    print(f"  {name + '+clip':10s} " + " | ".join(out))

# 4. stacked window A and B extrapolation per curve (own transit fit outside A and B)
print("per-curve residual (ppm) in A and B, fit (transit depth free via k-term, linear baseline) outside A and B:")
for name, c in curves.items():
    okc = np.all(np.isfinite(c), 0) & (np.median(c, 0) > 0)
    f = c[:, okc].sum(1)
    f = f / np.median(f)
    k = np.ones(n, bool)
    k[0] = False
    k[Aset] = False
    k[Bset] = False
    Y = np.vstack([np.ones_like(tt), tt, -(1 - tm) / p.rp ** 2]).T
    coef, *_ = np.linalg.lstsq(Y[k], f[k], rcond=None)
    res = f - Y @ coef
    sd = np.std(res[k])
    print(f"  {name:6s} A {res[Aset].mean() * 1e6:+6.0f}+-{sd / np.sqrt(len(Aset)) * 1e6:3.0f}  "
          f"B {res[Bset].mean() * 1e6:+6.0f}+-{sd / np.sqrt(len(Bset)) * 1e6:3.0f}  last5 {res[-5:].mean() * 1e6:+6.0f}  "
          f"B-first7 {res[140:147].mean() * 1e6:+6.0f}  rms {sd * 1e6:4.0f}")
