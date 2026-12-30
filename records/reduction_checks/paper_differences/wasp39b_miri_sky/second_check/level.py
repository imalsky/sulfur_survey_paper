"""Own test of (a): Eureka! v0.9 Stage 3+4 on the record's own segment, against the published light-curve level."""
import glob
import warnings

import h5py
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from scipy.interpolate import interp1d
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
Z = P + "/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/powell_sky/calints/S2_2026-12-22_wasp39b_miri_lrs_mirimage_run1/"

# ---------- ED1 images: does any background model vary across the trace beyond a constant or a line?
for t in ("Eureka!", "SPARTA", "Tiberius"):
    b = np.load(glob.glob(Z + "/ExtendedFigure1*/" + t + "_bkd.npy")[0], allow_pickle=False).astype(float)
    if t == "Eureka!":
        b = b.T[::-1]
    cols = np.arange(b.shape[1])
    use = np.abs(b).sum(axis=1) > 0
    bb = b[use]
    good = np.isfinite(bb) & (bb != 0)
    r0, r1 = [], []
    for row, g in zip(bb, good):
        if g.sum() < 20:
            continue
        r0.append(np.ptp(row[g]) / abs(row[g].mean()))
        r1.append(np.ptp(row[g] - np.polyval(np.polyfit(cols[g], row[g], 1), cols[g])) / abs(row[g].mean()))
    print(f"ED1 {t:9s} bkd {b.shape} rows used {len(r0)}; peak-to-peak/mean across columns: median {np.median(r0):.2e} max {np.max(r0):.2e}; about a line {np.median(r1):.2e} max {np.max(r1):.2e}")


def load(f, rows=(140, 393), cols=(11, 60)):
    with fits.open(f, memmap=False) as h:
        s = (slice(None), slice(*rows), slice(*cols))
        g = 3.1
        t = h[0].header["EFFINTTM"]
        sci = h["SCI"].data[s].astype(np.float64) * g * t
        err = h["ERR"].data[s].astype(np.float64) * g * t
        v0 = h["VAR_RNOISE"].data[s].astype(np.float64) * g**2 * t
        dq = h["DQ"].data[s]
        wave = h["WAVELENGTH"].data[slice(*rows), slice(*cols)].astype(float)
        time = np.array(h["INT_TIMES"].data["int_mid_BJD_TDB"]) if len(h["INT_TIMES"].data) else None
    mask = np.isfinite(sci) & np.isfinite(err) & np.isfinite(v0) & (dq % 2 == 0)
    return np.where(mask, sci, 0), np.where(mask, err, 0), np.where(mask, v0, 0), mask, wave, time


def clean_median(sci, err, mask):
    m = np.ma.median(np.ma.masked_where(~mask, sci), axis=0)
    bad = np.ma.getmaskarray(m)
    x = np.arange(m.shape[0])
    a = np.zeros(m.shape)
    for j in np.where((~bad).sum(axis=0) > 20)[0]:
        a[:, j] = interp1d(x[~bad[:, j]], m.data[~bad[:, j], j], fill_value="extrapolate")(x)
    sm = median_filter(a, size=(7, 1))
    me = np.ma.median(np.ma.masked_where(~mask, err), axis=0)
    out = np.ma.getmaskarray(sigma_clip((m - sm) / me, sigma=5, maxiters=None, axis=0, cenfunc="median")) | bad
    for j in np.where((~bad).sum(axis=0) > 20)[0]:
        a[:, j] = interp1d(x[~out[:, j]], m.data[~out[:, j], j], fill_value="extrapolate")(x)
    return a, out


def plain_bg(sci, mask, src, hw=11):
    """Row mean of the side columns, with the 5 sigma clip across columns; and in time as flag_bg does."""
    off = np.arange(sci.shape[2]) - src
    side = (off < -hw) | (off > hw)
    d = np.ma.masked_where(~mask, sci)[:, :, side]
    d = sigma_clip(d, sigma=5, maxiters=2, axis=0, cenfunc="median")
    for _ in range(4):
        z = np.ma.abs(d - d.mean(axis=2, keepdims=True)) / d.std(axis=2, keepdims=True)
        d = np.ma.masked_where(np.ma.filled(z, 0) > 5, d)
    return d.mean(axis=2).filled(np.nan)


def optimal(sub, mask, v0, bg, med, ap, fill_dead=False):
    s, m, v = sub[:, :, ap].copy(), mask[:, :, ap].copy(), v0[:, :, ap]
    p = np.clip(med[:, ap], 0, None)
    p = p / p.sum(axis=1, keepdims=True)
    spec = np.where(m, s, 0).sum(axis=2)
    for _ in range(12):
        expct = p[None] * spec[:, :, None]
        var = np.abs(expct + bg[:, :, None]) + v
        dev = np.abs(s - expct) * m / np.sqrt(var)
        loc = dev.argmax(axis=2)
        worst = np.take_along_axis(dev, loc[:, :, None], 2)[:, :, 0] > 10
        spec = (p * m * s / var).sum(axis=2) / (p * p * m / var).sum(axis=2)
        if not worst.any():
            break
        i, k = np.nonzero(worst)
        m[i, k, loc[i, k]] = False
    return spec


def channels(wave1d):
    lo = np.arange(28) * 0.25 + 5.0
    return [np.where((wave1d >= a) & (wave1d < a + 0.25))[0] for a in lo]


def blank_excess(src, cols=(11, 60), rows=(140, 393), hw=11, names=None, ng=100):
    """Median over blanks of 50-200 groups (or a chosen set) of sky / side mean - 1."""
    d = np.load(P + "/data/miri_blank_skies/blank_skies.npz")
    g = d["n_groups"]
    use = (g >= ng / 2) & (g <= 2 * ng) if names is None else np.isin(d["name"], names)
    sky = d["sky"][use][:, slice(*rows), slice(*cols)].astype(float)
    off = np.arange(sky.shape[2]) - src
    side = (off < -hw) | (off > hw)
    s = np.ma.masked_invalid(sky[:, :, side])
    for _ in range(4):
        z = np.ma.abs(s - s.mean(axis=2, keepdims=True)) / s.std(axis=2, keepdims=True)
        s = np.ma.masked_where(np.ma.filled(z, 0) > 5, s)
    e = sky / s.mean(axis=2, keepdims=True).filled(np.nan) - 1
    return e, d["name"][use], g[use]


if __name__ == "__main__":
    with h5py.File(Z + "/Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves/Eureka!_reduction-spectroscopic-light-curves.h5", "r") as h:
        t = h["time"][:]
        pub = np.array([h[f"f_{i:04d}"][:] for i in range(28)])
        w = np.array([h[f"w_{i:04d}"][()] for i in range(28)])
        fe = np.array([h[f"fe_{i:04d}"][:] for i in range(28)])
    f = glob.glob(Z + "/ExtendedFigure1*/*calints.fits")[0]
    sci, err, v0, mask, wave, tt = load(f)
    print("record segment", sci.shape, "times", tt[0], tt[-1], "| published", t[0], t[-1], t.size)
    i0 = int(np.argmin(np.abs(t - tt[0])))
    if abs(t[i0] - tt[0]) > 1e-4:
        t = t - 2400000.5
        i0 = int(np.argmin(np.abs(t - tt[0])))
    print("offset of segment start in the published curves", i0, "time mismatch (s)", (t[i0] - tt[0]) * 86400, (t[i0 + 199] - tt[199]) * 86400)
    # Source position: the first integration of the visit; here the first of the segment
    prof = np.where(mask[0], sci[0], np.nan)
    col = np.nansum(prof, axis=0)
    col = col - np.median(np.r_[col[:14], col[-14:]])
    src = int(np.argmax(col))
    print("brightest column (detector)", src + 11, " moment", 11 + (np.arange(49)[src-5:src+6] * col[src-5:src+6]).sum() / col[src-5:src+6].sum())
    med, _ = clean_median(sci, err, mask)
    print("source mask: dead aperture pixels", [(int(a) + 140, int(b) + 11) for a, b in np.argwhere(~mask.any(axis=0)) if src - 6 <= b <= src + 6])
    target = np.nanmean(pub[:, i0:i0 + 200], axis=1)
    bg = plain_bg(sci, mask, src)
    exc, names, ng = blank_excess(src)
    e = np.nanmedian(exc, axis=0)
    print("blanks", list(names), ng)
    res = {}
    for lab, ex in (("plain", None), ("blank-corrected", e)):
        for apn, a, b in (("10 cols src-5..+4", -5, 5), ("11 cols -5..+5", -5, 6), ("9 cols -4..+4", -4, 5), ("10 cols -4..+5", -4, 6)):
            full = bg[:, :, None] * (1 + (0 if ex is None else np.nan_to_num(ex)[None]))
            sub = np.where(mask, sci - full, 0)
            mm = med - np.median(full * np.ones_like(sci), axis=0)
            sp = optimal(sub, mask, v0, bg, mm, slice(src + a, src + b))
            ch = channels(wave[:, src])
            ours = np.array([sp[:, c].mean() for c in ch])
            res[lab, apn] = ours / target
    print("\nratio my extraction / published level, percent (minus 1)")
    keys = list(res)
    for k in range(28):
        print(f"{w[k]:6.3f} " + " ".join(f"{100 * (res[q][k] - 1):8.3f}" for q in keys))
    for q in keys:
        r = 100 * (res[q] - 1)
        s = w < 10
        print(q, f"mean {r[s].mean():.3f} sd {r[s].std():.3f} slope %/um {np.polyfit(w[s], r[s], 1)[0]:.3f} (5-10 um); 10-12: mean {r[~s].mean():.3f}")
    # box sum, no profile at all
    for apn, a, b in (("box10", -5, 5), ("box11", -5, 6)):
        filled = np.where(mask, sci, med[None])
        for lab, ex in (("plain", 0), ("corr", np.nan_to_num(e))):
            full = bg[:, :, None] * (1 + ex)
            bx = (filled - full)[:, :, src + a:src + b].sum(axis=2)
            ours = np.array([bx[:, c].mean() for c in channels(wave[:, src])])
            r = 100 * (ours / target - 1)
            print(apn, lab, f"mean {r[:20].mean():.3f} sd {r[:20].std():.3f} slope {np.polyfit(w[:20], r[:20], 1)[0]:.3f}")
    # star, sky, leftover
    star = np.array([sp[:, c].mean() for c in channels(wave[:, src])])
    sky = np.array([np.nanmean(bg[:, c]) for c in channels(wave[:, src])])
    print("sky per pixel over star per row:", np.round(sky / star, 4))
