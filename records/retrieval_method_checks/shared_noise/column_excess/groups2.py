"""Transit depth of every pixel and read group from the raw ramps: writes grp_<planet>.npz.

level [version, group, y, x]: mean out-of-transit signal in DN; dep: the depth filter applied to the same signal (minus depth times level).
Versions: 0 bias and reference pixels only, 1 with the pipeline's linearity polynomial. Column background is taken off per group.
"""
import glob, sys, numpy as np, cl
from astropy.io import fits
p, sb = sys.argv[1], sys.argv[2]
R = "/scratch/imalsky/crds_cache/references/jwst/nircam/jwst_nircam_"
L = fits.open(R + "linearity_0052.fits"); hs = fits.open(R + f"superbias_{sb}.fits")
print("superbias", hs[0].header.get("SUBARRAY"), hs[0].header.get("READPATT"), hs[1].data.shape, "linearity", L[1].data.shape, L[0].header.get("DETECTOR"), flush=True)
cf = L[1].data[:, :64, :].astype(np.float64); nol = (L["DQ"].data[:64].astype(np.int64) & (1048576 | 1)) > 0; cf[:, nol] = 0; cf[1][nol] = 1
bias = np.nan_to_num(hs[1].data[:64].astype(np.float32)); bad = np.logical_not(np.isfinite(cf).all(0)); cf[:, bad] = 0; cf[1][bad] = 1
m = np.nanmedian(np.where(cf[2] != 0, cf, np.nan)[:, 20:50, 20:-20], axis=(1, 2)); cm = m[:, None, None].astype(np.float32); print("mean polynomial", m, "scatter of c2", np.nanstd(cf[2, 24:44, 20:-20]))
d = cl.load(p); epf, clips = cl.lib.settings(p + "_F322W2")
f = sorted(glob.glob(f"{cl.lib.DATA}/{p}_F322W2/uncal/*uncal.fits"))
nint, ng = fits.getheader(f[0])["NINTS"], fits.getheader(f[0])["NGROUPS"]
keep = np.ones(nint, bool)
for a, b in clips: keep[a:b] = False
k = np.flatnonzero(keep); runs = np.split(k, np.flatnonzero(np.diff(k) > 1) + 1); n = int(d.navg)
pts = np.concatenate([r[: len(r) // n * n].reshape(-1, n) for r in runs]); assert len(pts) == len(d.t)
ld = [np.interp(3.2, d.mid, d.ld[:, q]) for q in (0, 1)]; P, f0 = cl.filt(d, ld, float(epf["rp"]) ** 2); oot = f0 > 1 - 1e-9
wP, w0 = np.zeros(nint), np.zeros(nint)
for i, q in enumerate(pts): wP[q] = P[i] / n; w0[q] = oot[i] / oot.sum() / n
wP2 = [np.zeros(nint) for _ in range(2)]; mid = float(epf["t0"])
for h, kk in enumerate(((d.t < mid) | oot, (d.t >= mid) | oot)):
    PP = cl.filt(d, ld, float(epf["rp"]) ** 2, kk)[0]
    for i, q in enumerate(pts): wP2[h][q] = PP[i] / n
W = np.stack([w0, wP, *wP2]); acc = np.zeros((4, 3, ng, 64, 2048)); i0 = 0; nh = 0
for fn in f:
    a = fits.getdata(fn, 1); m = len(a)
    for s in range(0, m, 100):
        x = a[s:s + 100].astype(np.float32) - bias; ref = np.concatenate([x[..., :4], x[..., -4:]], -1).mean((-1, -2), keepdims=True); x = x - ref
        y = np.zeros_like(x)
        for c in cf[::-1]: y = y * x + c.astype(np.float32)
        df = np.concatenate([x[:, :1], np.diff(x, axis=1)], 1); md = np.median(df, 0); sg = 1.4826 * np.median(np.abs(df - md), 0) + 3.0
        hit = (np.abs(df - md) > 6 * sg)[:, 1:].any(1); nh += hit.mean() / (nint / len(x)); mx = np.median(x, 0); my = np.median(y, 0)
        u = np.zeros_like(x)
        for c in cm[::-1]: u = u * x + c
        mu = np.median(u, 0); x, y, u = (np.where(hit[:, None], q0, q1) for q0, q1 in ((mx, x), (my, y), (mu, u)))
        w = W[:, i0 + s:i0 + s + len(x)]
        for v, z in enumerate((x, y, u)):
            z = z - np.median(np.concatenate([z[:, :, 6:16], z[:, :, 50:62]], 2), axis=2, keepdims=True)
            acc[:, v] += np.tensordot(w, z, (1, 0))
    i0 += m; print(fn[-22:-12], i0, flush=True)
assert i0 == nint; print('clipped fraction', nh)
np.savez(cl.X + f"grc_{p}.npz", level=acc[0], dep=acc[1], a=acc[2], b=acc[3], P=P, ref=float(epf["rp"]) ** 2)
print("DONE")
