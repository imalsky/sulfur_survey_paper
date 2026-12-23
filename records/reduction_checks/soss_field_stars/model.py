"""Light of dispersed neighbours in the target's order-1 box, predicted from Gaia alone, for every SOSS visit.

A neighbour's trace on the detector is the target's own trace image (our deep frame) moved by the star's offset in pixels and multiplied, wavelength by
wavelength, by the ratio of the two stars' PHOENIX spectra scaled to Gaia RP. The colour temperature comes from Gaia G-RP. Outside the subarray the target's
image is continued with its own profile, the extrapolated trace and the pandeia order efficiencies.
"""
import sys; sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else ".")
from geom import *
from scipy.ndimage import gaussian_filter1d, map_coordinates
sys.path.insert(0, "/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
J = "/home/imalsky/VULCAN_Project/vulcan-jwst-tool/data/"
HALF = 17.5                      # half of the pipeline's 35-pixel box
DX = (-2130, 265)                # pick-off mirror: offsets a neighbour can have and still reach the detector (aperture positions, from memory)
PADX, PADY = 420, 420
PA12 = (127.949 + 0.56126717, 2023.51, 245.859329)  # HAT-P-12b: MAST gs_v3_pa + V3I_YANG; its raw files are deleted
HOSTT = {"HAT-P-12b": 4650, "WASP-107b": 4425, "WASP-39b": 5485, "WASP-96b": 5540, "TOI-1130b": 4350, "WASP-166b": 6050}
WL = np.geomspace(0.33, 3.2, 6000)

def phoenix(teff, _c={}):
    teff = float(np.clip(teff, 2500, 6999)); t0 = int(teff // 100) * 100; key = (t0, round(teff - t0))
    if key not in _c:
        def one(t):
            d = fits.getdata(J + f"cdbs/grid/phoenix/phoenixm00/phoenixm00_{t}.fits"); return np.interp(WL, d["WAVELENGTH"] / 1e4, d["g45"])
        a = one(t0); w = (teff - t0) / 100
        _c[key] = a if w == 0 else a * (1 - w) + one(t0 + 100) * w
    return _c[key]
def band(b):
    a = np.loadtxt(O + f"dl/{b}.dat"); return np.interp(WL, a[:, 0] / 1e4, a[:, 1], left=0, right=0)
RP, GG = band("Grp"), band("G")
def syn(s, b): return np.trapz(s * b * WL, WL) / np.trapz(b * WL, WL)
vg = fits.getdata(J + "cdbs/calspec/alpha_lyr_stis_011.fits"); vega = np.interp(WL, vg["WAVELENGTH"] / 1e4, vg["FLUX"])
TG = np.arange(2500, 7000, 100)
CG = np.array([-2.5 * np.log10(syn(phoenix(t), GG) / syn(vega, GG) / (syn(phoenix(t), RP) / syn(vega, RP))) for t in TG])
def colour_teff(c): return float(np.interp(-c, -CG, TG)) if np.isfinite(c) else np.nan
def ratio(ti, rpi, tt, rpt, wl):
    a, b = phoenix(ti), phoenix(tt); r = (a / syn(a, RP)) / (b / syn(b, RP)) * 10 ** (-0.4 * (rpi - rpt))
    return np.interp(wl, WL, gaussian_filter1d(r, 25))   # 25 samples: R about 100
def eff(m, wl):
    f = {1: "ord1_speceff_20221003172003", 2: "ord2_speceff_20221003172003", 3: "ord3_speceff_20221003172003"}[m]
    d = fits.getdata(J + f"pandeia_data-2026.7-jwst/jwst/niriss/blaze/jwst_niriss_gr700xd-{f}.fits"); return np.interp(wl, d["Wavelength"], d["Throughput"])

class Frame:
    """Deep frame of a visit, its traces and wavelengths, and the extended image of the target used as the neighbour template."""
    def __init__(self, v):
        from pastasoss import get_soss_traces
        self.v = v; self.pa, self.yr, self.pw = header(v) or PA12
        self.d = self.load(v); self.cen = self.cent(v); self.wl1 = self.wave(get_soss_traces, "1"); self.off = offsets(v, self.pa, self.yr)
        t = "WASP-107b" if v == "WASP-166b" else v          # SUBSTRIP96 holds no orders 2 and 3: the visit with the same pupil angle lends its image
        D0, c = self.load(t), self.cent(t); self.dy_t = float(np.nanmedian(self.cen[1][100:1900] - c[1][100:1900]))
        x = np.arange(2048 + PADX); xs = x[:2048]
        y = {1: self.ext(xs, c[1], x, 1500), 2: self.ext(xs, c[2], x, 1200), 3: self.ext(xs, c[3], x, 350)}
        w = {1: self.lin(self.wl1, x), 2: self.lin(self.wave(get_soss_traces, "2"), x), 3: 0.9614 - 0.00032 * x}
        S = phoenix(HOSTT[t]); T = np.zeros((256 + PADY, 2048 + PADX)); yy = np.arange(256 + PADY)[:, None]
        dist = np.stack([np.abs(yy - y[m][None]) for m in (1, 2, 3)]); dist = np.where(np.isfinite(dist), dist, 1e9); self.order = dist.argmin(0) + 1
        near = dist.min(0) < 45
        T[:256, :2048] = np.where(near[:256, :2048], np.nan_to_num(D0), 0); T[:, :5] = 0; T[:, 2043:2048] = 0
        ref = {1: 2030, 2: 1500, 3: 500}; u = np.arange(-45, 46)
        for m in (1, 2, 3):
            pr = np.median([np.interp(u + y[m][k], np.arange(256), np.nan_to_num(D0[:, k]), left=0, right=0) for k in range(ref[m] - 6, ref[m] + 7)], 0); pr = np.clip(pr, 0, None)
            g = eff(m, w[m]) * np.interp(w[m], WL, S * WL); g = g / g[ref[m]]
            for k in range(2048 + PADX):
                yc = y[m][k]
                if not np.isfinite(yc) or yc > 256 + PADY + 40 or w[m][k] < 0.45: continue
                lo = 0 if k >= 2043 else 252
                T[lo:, k] += np.where(self.order[lo:, k] == m, np.interp(yy[lo:, 0] - yc, u, pr, left=0, right=0) * g[k], 0)
        if t != v:
            f0 = self.box(self.d, self.cen[1]); f1 = self.box(D0, c[1]); q = gaussian_filter1d(np.nan_to_num(f0 / f1, nan=1), 8); lam = np.where(self.order == 1, w[1], np.where(self.order == 2, w[2], w[3]))
            o = np.argsort(self.wl1[10:2035]); T *= np.interp(lam, self.wl1[10:2035][o], q[10:2035][o])
        self.T, self.y, self.w = T, y, w; self.lam = np.where(self.order == 1, w[1], np.where(self.order == 2, w[2], w[3]))
        self.F = self.box(self.d, self.cen[1])
    def load(self, v): return fits.getdata(glob.glob(D + v + "_SOSS/exotedrf/firstpass/*/Stage2/*deepframe.fits")[0], 1).astype(float)
    def cent(self, v):
        r = [x.split(",") for x in open(glob.glob(D + v + "_SOSS/exotedrf/firstpass/*/Stage2/*centroids.csv")[0]) if x[0].isdigit()]
        a = np.array([[f(z) for z in x] for x in r]); return {m: np.interp(np.arange(2048), a[:, 0][np.isfinite(a[:, m])], a[:, m][np.isfinite(a[:, m])], left=np.nan, right=np.nan) if np.isfinite(a[:, m]).any() else np.full(2048, np.nan) for m in (1, 2, 3)}
    @staticmethod
    def ext(xs, c, x, start):
        ok = np.isfinite(c); hi = xs[ok].max(); q = ok & (xs > min(start, hi - 300)); p = np.polyfit(xs[q], c[q], 3); out = np.polyval(p, x.astype(float))
        out[:2048][ok] = c[ok]; lo = xs[ok].min(); out[:lo] = c[lo]; pk = np.argmax(out[hi:]) + hi
        return out
    def wave(self, g, o):
        q = g(self.pw, o); return np.interp(np.arange(2048), q.x, q.wavelength, left=np.nan, right=np.nan)
    @staticmethod
    def lin(w, x):
        ok = np.flatnonzero(np.isfinite(w)); s, i = np.polyfit(ok[-300:], w[ok[-300:]], 1); a, b = np.polyfit(ok[:300], w[ok[:300]], 1)
        out = np.interp(x, ok, w[ok]); out = np.where(x > ok[-1], s * x + i, out); return np.where(x < ok[0], a * x + b, out)
    @staticmethod
    def box(im, cen):
        ny = im.shape[0]; out = np.zeros(2048); im = np.nan_to_num(im)
        for k in range(2048):
            lo, hi = cen[k] - HALF + 0.5, cen[k] + HALF + 0.5
            if not np.isfinite(lo): out[k] = np.nan; continue
            w = np.clip(np.minimum(np.arange(ny) + 1, hi) - np.maximum(np.arange(ny), lo), 0, 1); out[k] = (im[:, k] * w).sum()
        return out
    def image(self, i):
        """Predicted image of neighbour i on this visit's subarray (all orders), and the ratio's inputs."""
        ids, dx, dy, r, t = self.off; rp, g = r["phot_rp_mean_mag"], r["phot_g_mean_mag"]
        te = colour_teff(g[i] - rp[i]); te = te if np.isfinite(te) else (r["teff_gspphot"][i] if np.isfinite(r["teff_gspphot"][i]) else 4000.0)
        rpi = rp[i] if np.isfinite(rp[i]) else g[i] - 0.9
        R = np.interp(self.lam, WL[::4], ratio(te, rpi, HOSTT[self.v], rp[t], WL[::4]))
        ny = self.d.shape[0]; yy, xx = np.mgrid[0:ny, 0:2048].astype(float)
        return map_coordinates(self.T * R, [yy - dy[i] - self.dy_t, xx - dx[i]], order=1, cval=0), te, rpi
