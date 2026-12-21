"""WASP-96b G395H 4082/1: Stage 1 from raw (uncal) in variants, to find which exoTEDRF Stage 1 choice (if any) turns
the archive-like depth into the paper's.  One ramp fit (uniform OLS on the valid prefix of each ramp, 10-sigma jumps
dropped) and one extraction (exoTEDRF 2.5 do_box_extraction, width 8, at one fixed centroid trace) for every
variant, so variants differ only in the steps named.

Variant string: comma list of
  sat=crds|exo80      jwst SaturationStep (CRDS ref, n_pix_grow_sat 1) | exoTEDRF flag_saturated_pixels (80 % of
                      61537/60000 DN raw, 1-pixel neighbours)
  bias=crds|custom0   jwst SuperBiasStep | exoTEDRF custom superbias (median of group 0 over all integrations)
  refpix=1|0          jwst RefPixStep
  oof=0|1             exoTEDRF oneoverfstep_nirspec 'median' at the group level (16-px trace mask)
  lin=1|0             jwst LinearityStep
  ioof=0|1            the same column median at the integration level after the ramp fit
  jump=ramp|none|time up-the-ramp 10-sigma (default) | none | exoTEDRF time-domain flagging
  save=1              also save the rate cube (after bad-pixel interpolation)
usage: proc_raw.py DET NAME VARIANT"""
import glob, os, sys, time
import numpy as np
import bottleneck as bn
from astropy.io import fits

DET, NAME, VAR = sys.argv[1], sys.argv[2], sys.argv[3]
opt = dict(kv.split("=") for kv in VAR.split(","))
RAW = "/scratch/imalsky/w96gap/uncal"
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_gap/out/raw"
os.makedirs(OUT, exist_ok=True)
files = sorted(glob.glob(f"{RAW}/*{DET}_uncal.fits"))
assert len(files) == 2, files
from jwst import datamodels
from jwst.dq_init import DQInitStep
from jwst.saturation import SaturationStep
from jwst.superbias import SuperBiasStep
from jwst.refpix import RefPixStep
from jwst.linearity import LinearityStep

T0 = time.time()
def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)

SAT_EXO = 0.8 * (61537 if DET == "nrs1" else 60000)
# fixed centroid trace for the 1/f mask and the extraction: from the archive rateints median frame
arch = sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/wasp96b_depth/mast/*" + DET + "_rateints.fits"))
med = np.nanmedian(np.concatenate([fits.getdata(f, "SCI") for f in arch]), 0)
ny, nx = med.shape
yy = np.arange(ny)[:, None]
pk = np.nanargmax(np.where(np.isfinite(med), med, -1), axis=0)
win = np.abs(yy - pk[None]) <= 3
m2 = np.where(win & np.isfinite(med) & (med > 0), med, 0)
cen = (yy * m2).sum(0) / np.maximum(m2.sum(0), 1e-9)
lit = np.nanmax(med, 0) > 0.05 * np.nanpercentile(np.nanmax(med, 0), 95)
xs = np.arange(nx)
pp = np.polyfit(xs[lit], cen[lit], 4)
ypos = np.polyval(pp, xs)
low = np.clip(ypos - 8, 0, ny).astype(int); up = np.clip(ypos + 8, 0, ny).astype(int)
tracemask = np.zeros((ny, nx), bool)
for x in range(nx):
    tracemask[low[x]:up[x], x] = True

def colmedian(cube, bad2d):
    """median over unmasked rows of each column; cube (..., ny, nx)"""
    m = tracemask | bad2d
    c = np.where(m, np.nan, cube)
    return bn.nanmedian(c, axis=-2)

# custom superbias from group 0 of all integrations of both segments
if opt.get("bias") == "custom0":
    g0 = np.concatenate([fits.getdata(f, "SCI")[:, 0].astype(np.float32) for f in files])
    superbias = bn.nanmedian(g0, axis=0)
    del g0

spec, times, cubes = [], [], []
for f in files:
    log("segment", os.path.basename(f))
    m = DQInitStep.call(f)
    if opt.get("sat") == "crds":
        m = SaturationStep.call(m)
    elif opt.get("sat") == "exo80":
        inds = m.data >= SAT_EXO
        ii = np.where(inds)
        for i, g, y, x in zip(*ii):
            inds[i, g, max(y - 1, 0):y + 2, max(x - 1, 0):x + 2] = True
        m.groupdq |= (2 * inds).astype(np.uint8)
        log("exo80 saturated group-pixels", int(inds.sum()))
    if opt.get("bias") == "crds":
        m = SuperBiasStep.call(m)
    elif opt.get("bias") == "custom0":
        m.data = m.data - superbias[None, None]
    if opt.get("refpix") == "1":
        m = RefPixStep.call(m)
    bad2d = (m.pixeldq & 1) > 0
    if opt.get("oof") == "1":
        dc = colmedian(m.data, bad2d)  # nint, ngroup, nx
        m.data = m.data - np.nan_to_num(dc)[:, :, None, :]
        log("group-level 1/f done")
    if opt.get("lin", "1") == "1":
        m = LinearityStep.call(m)
    D = m.data.astype(np.float32); gdq = m.groupdq; tg = m.meta.exposure.group_time
    times.append(np.asarray(m.int_times["int_mid_BJD_TDB"], dtype="<f8"))
    n, G = D.shape[:2]
    valid = (gdq & 3) == 0
    # valid prefix length L (first invalid group ends the ramp)
    L = np.where(valid.all(1), G, np.argmin(valid, axis=1))
    d = np.diff(D, axis=1)
    k = np.arange(G - 1, dtype=np.float32)[None, :, None, None]
    okd = k < (L[:, None] - 1)
    dd = np.where(okd, d, np.nan)
    md = bn.nanmedian(dd, axis=1)
    mad = 1.4826 * bn.nanmedian(np.abs(dd - md[:, None]), axis=1)
    jmode = opt.get("jump", "ramp")
    if jmode == "ramp":
        jump = np.abs(dd - md[:, None]) > 10 * np.maximum(mad, 1.0)[:, None]
    elif jmode == "none":
        jump = np.zeros(dd.shape, bool)
    elif jmode == "time":
        # exoTEDRF jumpstep_in_time (flag_up_ramp False): per group, |cube - medfilt_time(5)| / p2p scatter >= 10,
        # cube above its 10th percentile, reset-artifact pixels never flagged; a flagged group drops its incoming diff
        from scipy.ndimage import median_filter
        mx = 62 if DET == "nrs1" else 58
        i0 = m.meta.exposure.integration_start
        art = np.zeros((n, ny, nx), bool)
        for j, jj in enumerate(range(i0, min(m.meta.exposure.integration_end, mx))):
            art[j, max(mx - (jj + 2), 0):max(min(mx - jj, ny), 0), :] = True
        gflag = np.zeros((n, G, ny, nx), bool)
        for g in range(G):
            cg = D[:, g]
            filt = median_filter(cg, (5, 1, 1))
            filt[-2:], filt[:2] = filt[-3], filt[3]
            sc = np.median(np.abs(0.5 * (cg[0:-2] + cg[2:]) - cg[1:-1]), axis=0)
            sc = np.where(sc == 0, np.inf, sc)
            gflag[:, g] = (np.abs(cg - filt) / sc >= 10) & (cg > np.nanpercentile(cg, 10)) & np.logical_not(art)
        jump = gflag[:, 1:]
        log("time-domain flags", int(gflag.sum()), " artifact pixels this segment", int(art.sum()))
    w = np.clip((k + 1) * (L[:, None] - 1 - k), 0, None).astype(np.float32)
    w = np.where(okd & ~jump, w, 0)
    slope = (np.nansum(w * np.nan_to_num(dd), axis=1) / np.maximum(w.sum(1), 1e-9)) / tg
    slope[(w.sum(1) == 0)] = np.nan
    log("ramp fit done; jumps", int(jump.sum()), " pixels with L<G", int((L < G).sum()))
    del D, d, dd, w, jump, okd
    if opt.get("ioof") == "1":
        dc = colmedian(slope, bad2d)
        slope = slope - np.nan_to_num(dc)[:, None, :]
    # bad pixels: interpolate along x per integration (as exoTEDRF badpix, x box) -- same in every variant
    bp = bad2d | ~np.isfinite(slope).all(0)
    for j in range(ny):
        b = bp[j]
        if b.any():
            for i in range(n):
                slope[i, j, b] = np.interp(xs[b], xs[~b], slope[i, j, ~b])
    # exoTEDRF do_box_extraction, width 8
    eu = np.minimum(ypos + 4, ny); el = np.maximum(ypos - 4, 0)
    upw = np.floor(eu).astype(int); loww = np.ceil(el).astype(int)
    fl = np.zeros((n, nx))
    for x in range(nx):
        s = slope[:, loww[x]:upw[x], x].sum(1)
        if not (eu[x] >= ny - 1 or el[x] == 0):
            s = s + (eu[x] % 1) * slope[:, upw[x], x] + (1 - el[x] % 1) * slope[:, loww[x] - 1, x]
        fl[:, x] = s
    spec.append(fl)
    if opt.get("save") == "1":
        cubes.append(slope.astype(np.float32))
    del m, slope
np.savez(f"{OUT}/{DET}_{NAME}.npz", spec=np.concatenate(spec), t=np.concatenate(times), ypos=ypos, variant=VAR)
if cubes:
    np.save(f"{OUT}/{DET}_{NAME}_cube.npy", np.concatenate(cubes))
log("saved", f"{OUT}/{DET}_{NAME}.npz")
