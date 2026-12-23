"""Row-by-row test: Eureka! Stages 1-2 of one visit with the production control files, one segment at a time, with an
optional transit injected into the raw ramps.

Per segment: the uncal file is split into NPART files of consecutive integrations (memory), optionally injected,
run through Stage 1 and 2, and the calints kept with SCI, ERR, DQ (GZIP tile-compressed, lossless), VAR_RNOISE,
WAVELENGTH, INT_TIMES (VAR_POISSON and VAR_FLAT dropped: Eureka! NIRCam Stage 3 does not read them). The uncal
segment is deleted after its calints exist (DELETE_UNCAL=1).

Injection (MODE inj or stress), into the raw DN of every group, with unbiased stochastic rounding floor(x + U[0,1)):
  raw'[i, g, y, x] = raw - delta(t_i, x) * star(y, x) * (TFRAME + g * TGROUP),  ZEROFRAME' = Z - delta * star * TFRAME
  (one frame per group, no dropped frames: group g is read TFRAME + g TGROUP after the reset)
star(y, x) [DN/s]: the starlight only. From the first processed part: median over integrations of the last-minus-
first-group slope, minus a per-column straight line in y fitted to rows 5-63 beyond bg_hw of the trace (the
production background model, three 7-sigma passes). So pedestal, dark and the sky stay fixed; the trace, its wings,
and whatever the unlit columns hold above the column line are dimmed. Reference pixels are left alone.
MODE stress: in the unlit columns star is replaced by A_UP * P(y), P the trace's normalised row profile and A_UP
the upper limit of trace-shaped light in the unlit columns measured from the real frames (measure_unlit.py).
delta(t, x) = depth(lambda(x)) * u(t): depth from rowcfg.inj_depth_ppm on the production Stage 3 wavelength of
column x (unlit columns: the flux-weighted mean depth over the lit columns); u(t) = (1 - lc(t)) / rp^2, a batman
transit at the production orbit (orbit.json) with u = [0.1, 0.1], so u is the deficit of a unit-depth transit.
usage: s12.py TARGET MODE(real|inj|stress) NCORES OUTDIR SEG [SEG ...]
"""
import glob
import json
import os
import re
import shutil
import sys
import time
import zlib

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rowcfg import P, R, VISITS, inj_depth_ppm  # noqa: E402

DROP = ("VAR_POISSON", "VAR_FLAT")
REF = "/scratch/imalsky/crds_cache/references/jwst/nircam"
LIN, SB = "jwst_nircam_linearity_0052.fits", "jwst_nircam_superbias_0211.fits"  # the files Stage 1 used (R_LINEAR, R_SUPERB)


def lin_refs(r0, ny):
    co = fits.getdata(f"{REF}/{LIN}", "COEFFS")[:, r0:r0 + ny].astype(np.float64)
    sb = fits.getdata(f"{REF}/{SB}", "SCI")[r0:r0 + ny].astype(np.float64)
    # pixels without coefficients are not corrected by Stage 1 (NO_LIN_CORR): identity polynomial
    nolin = np.logical_not(np.all(np.isfinite(co), axis=0))
    co[:, nolin] = 0.0
    co[1, nolin] = 1.0
    return co, np.nan_to_num(sb)


def L(co, D):
    out = np.zeros_like(D)
    for c in co[::-1]:
        out = out * D + c
    return out


def Lp(co, D):
    out = np.zeros_like(D)
    n = co.shape[0]
    for k in range(n - 1, 0, -1):
        out = out * D + k * co[k]
    return out


def refpix_level(D):
    """Reference-pixel level of one group frame (ny, nx) or a stack (..., ny, nx): per amplifier (512 columns) and
    odd/even column, the median of reference rows 0-3, as the refpix step removes it before linearity."""
    out = np.zeros_like(D)
    for a in range(D.shape[-1] // 512):
        for par in (0, 1):
            c = np.arange(a * 512 + par, (a + 1) * 512, 2)
            out[..., c] = np.median(D[..., :4, c], axis=(-2, -1))[..., None, None]
    return out


def unlin(co, D, target):
    """D' with L(D') = target, from D (two Newton steps; the change is a small fraction of D)."""
    x = D.copy()
    for _ in range(3):
        x = x - (L(co, x) - target) / Lp(co, x)
    # pixels without a usable correction (non-finite or flat polynomial): the plain raw deficit
    bad = np.logical_not(np.isfinite(x)) | np.logical_not(Lp(co, D) > 0.5)
    return np.where(bad, D - (L(co, D) - target), x)


def setkey(text, key, value):
    new, n = re.subn(rf"(?m)^{key}\s+.*$", f"{key} {value}", text)
    if n != 1:
        raise ValueError(f"{key}: {n} lines")
    return new


def split(path, outdir, npart):
    from jwst import datamodels
    m = datamodels.open(path)
    n = m.data.shape[0]
    s0 = m.meta.exposure.integration_start
    edges = np.linspace(0, n, npart + 1).astype(int)
    base = os.path.basename(path).replace("_nrcalong_uncal.fits", "")
    out = []
    for k in range(npart):
        a, b = edges[k], edges[k + 1]
        p = m.copy()
        p.data = m.data[a:b].copy()
        if getattr(p, "zeroframe", None) is not None and p.zeroframe is not None and p.zeroframe.size:
            p.zeroframe = m.zeroframe[a:b].copy()
        if p.int_times is not None and len(m.int_times):
            p.int_times = m.int_times[a:b].copy()
        p.meta.exposure.integration_start = s0 + a
        p.meta.exposure.integration_end = s0 + b - 1
        fn = f"{outdir}{base}p{k + 1}_nrcalong_uncal.fits"
        p.meta.filename = os.path.basename(fn)
        p.save(fn)
        p.close()
        out.append(fn)
    m.close()
    return out


def prod_info(target):
    """Production Stage 3: wavelength per full-frame column, trace row, bg_hw; production orbit."""
    import h5py
    T = f"{P}/data/inhouse_reductions/{target}"
    f = glob.glob(f"{T}/nrcalong/Stage3/S3_*/ap*_bg*/*SpecData.h5")[0]
    with h5py.File(f, "r") as h:
        x, w = h["x"][:], h["wave_1d"][:]
        yc = 5 + float(np.nanmedian(h["centroid_y"][:]))
        med = np.nanmedian(h["optspec"][:], axis=0)
    bg_hw = int(re.search(r"_bg(\d+)", f).group(1))
    orb = json.load(open(f"{T}/orbit.json"))["detectors"]["nrcalong"]
    return x, w, yc, bg_hw, med, orb


def star_model(d, tgroup, yc, bg_hw):
    """Starlight in DN/s per pixel from one part's raw ramps (see module docstring)."""
    ngrp = d.shape[1]
    slope = np.median((d[:, -1].astype(np.float64) - d[:, 0]) / ((ngrp - 1) * tgroup), axis=0)
    ny, nx = slope.shape
    rows = np.arange(ny)
    sel0 = (rows >= 5) & (np.abs(rows - yc) > bg_hw)
    A = np.vstack([np.ones(ny), rows - 32.0]).T
    bg = np.zeros_like(slope)
    for c in range(nx):
        w = sel0.copy()
        for _ in range(3):
            co = np.linalg.lstsq(A[w], slope[w, c], rcond=None)[0]
            res = slope[:, c] - A @ co
            sd = 1.4826 * np.median(np.abs(res[w]))
            w = sel0 & (np.abs(res) <= 7 * sd)
        bg[:, c] = A @ co
    star = slope - bg
    star[:4] = 0.0
    star[:, :4] = 0.0
    star[:, -4:] = 0.0
    return star


def inject(part, target, mode, cache):
    v = VISITS[target]
    with fits.open(part, mode="update", memmap=False) as h:
        d = h["SCI"].data
        tgroup, tframe = float(h["SCI"].header.get("TGROUP", h[0].header["TGROUP"])), float(h[0].header["TFRAME"])
        assert int(h[0].header["NFRAMES"]) == 1 and int(h[0].header.get("DRPFRMS1", 0)) == 0, "group times assume 1 frame"
        it = h["INT_TIMES"].data
        i0, i1 = int(h[0].header["INTSTART"]), int(h[0].header["INTEND"])
        sel = (it["integration_number"] >= i0) & (it["integration_number"] <= i1)
        t = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)  # INT_TIMES holds BJD_TDB - 2400000.5
        assert len(t) == d.shape[0], (len(t), d.shape)
        if "star" not in cache:
            # one model for the whole visit, built beforehand from an out-of-transit segment (make_model)
            z = np.load(f"{R}/{target}/inj_{mode}_model.npz")
            co, sb = lin_refs(int(h[0].header["SUBSTRT2"]) - 1, d.shape[2])
            cache.update(star=z["star"], dep=z["dep_ppm"] * 1e-6, p=transit_params(target), co=co, sb=sb)
        star, dep, p = cache["star"], cache["dep"], cache["p"]
        assert abs(np.median(t) - p.t0) < 1.0, (np.median(t), p.t0)
        import batman
        U = shape_per_column(target, t, p, d.shape[3])  # (nint, nx): each column's unit-depth deficit, its bin's LD
        u = U.max(axis=1)
        rng = np.random.default_rng(zlib.crc32(f"{os.path.basename(part)}|{mode}".encode()))
        ngrp = d.shape[1]
        out = np.empty_like(d)
        co, sb = cache["co"], cache["sb"]
        for i in range(d.shape[0]):
            dimm = (U[i] * dep)[None, :] * star  # linearised DN/s removed
            for g in range(ngrp):
                D = d[i, g].astype(np.float64) - sb
                ref = refpix_level(D)
                D = D - ref
                x = D
                if u[i] > 0:
                    x = unlin(co, D, L(co, D) - dimm * (tframe + g * tgroup))
                out[i, g] = np.clip(np.floor(x + ref + sb + rng.random(x.shape)), 0, 65535).astype(d.dtype)
        h["SCI"].data = out
        if "ZEROFRAME" in h:
            z = h["ZEROFRAME"].data
            zz = np.empty_like(z)
            for i in range(z.shape[0]):
                D = z[i].astype(np.float64) - sb
                ref = refpix_level(D)
                D = D - ref
                x = D
                if u[i] > 0:
                    x = unlin(co, D, L(co, D) - (U[i] * dep)[None, :] * star * tframe)
                zz[i] = np.clip(np.floor(x + ref + sb + rng.random(x.shape)), 0, 65535).astype(z.dtype)
            h["ZEROFRAME"].data = zz
        h.flush()
    print(f"INJECTED {os.path.basename(part)} umax {u.max():.3f}", flush=True)



def ld_columns(target, nx):
    """Each full-frame column's quadratic limb darkening: that of the production Stage 4 pub bin holding its
    wavelength (the coefficients the production fit holds); columns outside every bin get the mean."""
    import h5py
    T = f"{P}/data/inhouse_reductions/{target}"
    x, w, *_ = prod_info(target)
    f = glob.glob(f"{T}/nrcalong/Stage4_pub/S4_*/*/*LCData.h5")[0]
    with h5py.File(f, "r") as h:
        lo, hi, ld = h["wave_low"][:], h["wave_hi"][:], h["exotic-ld_quad"][:]
    out = np.tile(np.nanmean(ld, axis=0), (nx, 1))
    for a, b, c in zip(lo, hi, ld):
        out[np.asarray(x)[(w >= a) & (w < b)]] = c
    return out


def shape_per_column(target, t, p, nx):
    import batman
    ldc = ld_columns(target, nx)
    U = np.zeros((len(t), nx))
    for c in np.unique(ldc, axis=0):
        q = batman.TransitParams()
        q.t0, q.per, q.rp, q.a, q.inc, q.ecc, q.w = p.t0, p.per, p.rp, p.a, p.inc, 0.0, 90.0
        q.limb_dark, q.u = "quadratic", list(c)
        cols = np.all(ldc == c, axis=1)
        U[:, cols] = ((1.0 - batman.TransitModel(q, t).light_curve(q)) / q.rp**2)[:, None]
    return U


def transit_params(target):
    import batman
    T = f"{P}/data/inhouse_reductions/{target}"
    orb = json.load(open(f"{T}/orbit.json"))["detectors"]["nrcalong"]
    p = batman.TransitParams()
    p.t0, p.per = orb["t0_bmjd"], float(re.search(r"period = ([0-9.]+)", open(
        f"{R}/frozen/code/reduction_pipeline/targets.toml").read().split(f"[{target}]")[1]).group(1))
    p.a, p.inc, p.ecc, p.w, p.rp = orb["a_rs"], orb["inc"], 0.0, 90.0, orb["rp"]
    p.limb_dark, p.u = "quadratic", [0.1, 0.1]
    return p


def make_model(uncal, target, mode, nint=400):
    """Star model and depth per column from the first nint integrations of an out-of-transit uncal segment."""
    v = VISITS[target]
    with fits.open(uncal, memmap=False) as h:
        d = np.array(h["SCI"].data[:nint])
        tgroup = float(h["SCI"].header.get("TGROUP", h[0].header["TGROUP"]))
        r0 = int(h[0].header["SUBSTRT2"]) - 1
        t = np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
    p = transit_params(target)
    if os.environ.get("ALLOW_TRANSIT_MODEL") != "1":
        assert np.all((1.0 - __import__("batman").TransitModel(p, t[:nint]).light_curve(p)) == 0), "segment in transit"
    cache = {}
    x, w, yc, bg_hw, med, orb = prod_info(target)
    co, sb = lin_refs(r0, d.shape[2])
    D = d.astype(np.float64) - sb
    D = D - refpix_level(D)  # the refpix step removes this level (about 11800 DN here) before linearity
    dl = np.stack([L(co, D[:, g]) for g in range(d.shape[1])], axis=1)  # linearised counts
    star = star_model(dl, tgroup, yc, bg_hw)
    nx = star.shape[1]
    lam = np.full(nx, np.nan)
    lam[x] = w
    dep = np.zeros(nx)
    dep[x] = inj_depth_ppm(w, target)
    wgt = np.clip(np.nansum(np.clip(star, 0, None)[:, x], axis=0), 0, None)
    dep_white = float(np.sum(wgt * dep[x]) / np.sum(wgt))
    lit = np.zeros(nx, bool)
    lit[x] = True
    dep[np.logical_not(lit)] = dep_white
    c0, c1 = v["unlit"]
    # starlight only within bg_hw of the trace: beyond it the slope minus the column line is the row
    # pattern and noise, not light (rows beyond bg_hw are the production background region)
    rows = np.arange(star.shape[0])
    star[np.abs(rows - yc) > bg_hw] = 0.0
    # unlit columns: trace-shaped light at the level measured on the real frames (measure_unlit.py), as a
    # fraction of the median lit-column trace flux; inj uses max(A, 0), stress the upper limit A_UP
    lim = json.load(open(f"{R}/{target}/unlit_limit.json"))
    frac = lim["a_up_over_trace"] if mode == "stress" else max(lim["a_over_trace"], 0.0)
    tot = np.sum(star[:, x], axis=0)
    ok = tot > np.percentile(tot, 50)
    prof = np.median(star[:, x][:, ok] / tot[ok], axis=1)
    star[:, c0:c1] = frac * float(np.median(tot[ok])) * prof[:, None]
    cache["unlit_frac"] = frac
    np.savez(f"{R}/{target}/inj_{mode}_model.npz", star=star, dep_ppm=dep, lam=lam, dep_white=dep_white,
             unlit_frac=cache["unlit_frac"])
    print(f"MODEL {mode} unlit_frac {cache['unlit_frac']:.3e} dep_white {dep_white:.1f}", flush=True)


if __name__ == "__main__" and sys.argv[1] == "model":
    make_model(sys.argv[2], sys.argv[3], sys.argv[4])
    sys.exit(0)

def main():
    target, mode, ncores, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    segs = sys.argv[5:]
    from eureka.S1_detector_processing.s1_process import rampfitJWST
    from eureka.S2_calibrations.s2_calibrate import calibrateJWST

    T = f"{P}/data/inhouse_reductions/{target}"
    s1 = open(glob.glob(f"{T}/ecf/nrcalong/s1/S1_*.ecf")[0]).read()
    s2 = open(glob.glob(f"{T}/ecf/nrcalong/s2/S2_*.ecf")[0]).read()
    os.makedirs(outdir, exist_ok=True)
    work = f"{R}/{target}/work_{mode}"
    cache = {}
    for seg in segs:
        t0 = time.time()
        floor = float(os.environ.get("FLOOR_GB", "25"))
        while True:  # pause below the free-space floor rather than fail (other jobs share the quota)
            free = int(os.popen("quota -w | awk '/sda1/{print $3-$2}'").read().split()[0]) / 1e6
            if free >= floor:
                break
            print(f"home quota free {free:.1f} GB < {floor} GB: waiting before seg {seg}", flush=True)
            time.sleep(120)
        uncal = glob.glob(f"{R}/{target}/uncal/*-seg{seg}_nrcalong_uncal.fits")
        if len(uncal) != 1:
            raise FileNotFoundError(seg)
        top = f"{work}/seg{seg}/"
        if os.path.exists(top):
            shutil.rmtree(top)
        os.makedirs(f"{top}uncal")
        parts = split(uncal[0], f"{top}uncal/", int(os.environ.get("NPART", "2")))
        if mode != "real":
            for p in parts:
                inject(p, target, mode, cache)
        ecf1 = f"{top}ecf1/"
        os.makedirs(ecf1)
        t = setkey(s1, "topdir", top)
        t = setkey(t, "inputdir", "uncal/")
        t = setkey(t, "outputdir", "Stage1/")
        t = setkey(t, "maximum_cores", f"'{ncores}'")
        t = setkey(t, "ncpu", str(ncores))
        open(f"{ecf1}S1_row.ecf", "w").write(t)
        rampfitJWST("row", ecf_path=ecf1)
        s1out = glob.glob(f"{top}Stage1/S1_*")
        ecf2 = f"{top}ecf2/"
        os.makedirs(ecf2)
        t = setkey(s2, "topdir", top)
        t = setkey(t, "inputdir", os.path.relpath(s1out[0], top) + "/")
        t = setkey(t, "outputdir", "Stage2/")
        open(f"{ecf2}S2_row.ecf", "w").write(t)
        calibrateJWST("row", ecf_path=ecf2)
        shutil.rmtree(s1out[0])
        cal = glob.glob(f"{top}Stage2/S2_*/*calints.fits")
        if len(cal) != len(parts):
            raise RuntimeError(f"seg {seg}: {cal}")
        for c in cal:
            with fits.open(c) as h:
                keep = fits.HDUList([fits.CompImageHDU(x.data, x.header, name="DQ", compression_type="GZIP_1")
                                     if x.name == "DQ" else x for x in h if x.name not in DROP])
                tmp = f"{outdir}/{os.path.basename(c)}.tmp"
                keep.writeto(tmp, overwrite=True)
                os.replace(tmp, f"{outdir}/{os.path.basename(c)}")
        shutil.rmtree(top)
        if os.environ.get("DELETE_UNCAL") == "1":
            os.remove(uncal[0])
        print(f"SEGDONE {target} {mode} seg{seg} {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
