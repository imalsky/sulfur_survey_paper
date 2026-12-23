"""HD 189733b F322W2 against the neighbour-free HD 209458b F322W2: is there a second trace at the predicted +8 rows?"""
import sys, csv, math, glob, numpy as np
from astropy.io import fits
sys.path.insert(0, sys.argv[1]); import geom
B = geom.D; ids, ra, dec, r = geom.gaia("HD189733", 2022.6); t = np.nanargmin(r["phot_g_mean_mag"]); s = np.hypot((ra - ra[t]) * np.cos(np.radians(dec[t])), dec - dec[t]) * 3600
for i in np.argsort(s)[:7]: print("  %.2f arcsec G %.2f BP %.2f RP %.2f Teff %.0f pm %.0f %.0f" % (s[i], *(r[k][i] for k in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "teff_gspphot", "pmra", "pmdec"))))
def prof(v):
    f = sorted(glob.glob(B + v + "/uncal/*seg002*uncal.fits") or glob.glob(B + v + "/uncal/*uncal.fits"))[0]
    with fits.open(f, memmap=True, do_not_scale_image_data=True) as h:
        d = h["SCI"].section; sh = h["SCI"].shape; print(v, f.split("/")[-1], sh); n = min(60, sh[0]); x = d[:n, sh[1] - 1].astype(np.float32) - d[:n, 0].astype(np.float32)  # the uint16 zero point cancels
    im = np.median(x, 0); im = im - np.median(im[5:], 0) * 0; bg = np.median(np.r_[im[6:12], im[-8:-2]], 0); return im - bg
A, C = prof("HD189733b_F322W2"), prof("HD209458b_F322W2")
def aligned(im, a, b):
    p = np.median(im[:, a:b], 1); p = p - np.median(p[6:12]); y = np.arange(p.size); q = p.clip(0); k = np.argmax(q); w = slice(k - 6, k + 7); c = (q[w] * y[w]).sum() / q[w].sum(); u = np.arange(-20, 21); g = np.interp(u + c, y, p); return g / g[np.abs(u) <= 9].sum(), c
for a, b in ((200, 500), (500, 800), (800, 1100), (1100, 1400), (1400, 1650)):
    p, c = aligned(A, a, b); q, e = aligned(C, a, b); print("columns %d-%d, rows %.1f and %.1f; HD189733 minus HD209458 profile, 1e-4 of the box flux, rows -14 to +14:" % (a, b, c, e), " ".join("%.0f" % (1e4 * z) for z in (p - q)[6:35]))
