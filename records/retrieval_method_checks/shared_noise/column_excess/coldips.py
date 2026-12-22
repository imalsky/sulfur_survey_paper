"""Per-column excess in fake dips (no dimming) and in the real transit; noise from the light curves, white and as measured."""
import numpy as np, h5py, glob, cl
from colscale import hp
from types import SimpleNamespace
for p in ("HD189733b", "HD209458b", "WASP-80b", "WASP-107b"):
    d = cl.load(p); u = (d.wave > d.lo[0]) & (d.wave < 3.98); n = d.F[u]; n = n / n.mean(1)[:, None]; ref = float(d.epf["rp"]) ** 2
    ld = [np.interp(3.2, d.mid, d.ld[:, q]) for q in (0, 1)]; P, f0 = cl.filt(d, ld, ref)
    base = [f0, f0 * (d.t - d.t.mean())] + ([f0 * np.exp(-d.r1 * (d.t - d.t0start))] if d.r1 else [])
    g = (1 - f0) / ref; dur = np.ptp(d.t[f0 < 1 - ref / 2]); T0 = float(d.epf["t0"])
    X = np.stack(base + [-g], 1); res = n - (n @ np.linalg.pinv(X).T) @ X.T; s2 = res.var(1) * len(d.t) / (len(d.t) - 4)
    # successive differences give the fast noise alone
    fast = np.var(np.diff(res, axis=1), axis=1) / 2
    y = n @ P; print(f"{p}: transit: hp variance {hp(y,20).var()*1e12:.0f} ppm2, white from residuals {np.mean(s2)*(P@P)*1e12:.0f}, from differences {np.mean(fast)*(P@P)*1e12:.0f}")
    for k in (-1.4, -1.2, -1.0, -0.8, -0.6, 0.6, 0.8, 1.0, 1.2, 1.4):
        e = SimpleNamespace(epf=dict(d.epf, t0=str(T0 + k * dur)), ld=[ld], t_int=d.t_int); gg = (1 - cl.lib.transit(e, 0, ref)) / ref
        Q = np.linalg.pinv(np.stack(base + [-g, -gg], 1))[-1]
        if Q @ Q > 9 * (P @ P) or gg.max() < 0.5: continue
        v = hp(n @ Q, 20); print(f"   fake dip at {k:+.1f} durations: variance over white {v.var()/(np.mean(s2)*(Q@Q)*0.98):.2f}  (real transit {hp(y,20).var()/(np.mean(s2)*(P@P)*0.98):.2f})")
    h = h5py.File(glob.glob(f"{cl.lib.DATA}/{p}_F322W2/nrcalong/Stage3/**/*SpecData.h5", recursive=True)[0]); print("   centroid row", np.nanmedian(h["centroid_y"][:]), "+ ywindow", h.attrs["ywindow"], "peak pixel (medflux)", np.nanmax(d.medflux))
