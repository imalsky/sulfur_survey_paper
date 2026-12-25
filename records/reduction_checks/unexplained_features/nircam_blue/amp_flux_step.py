"""Step in the stellar counts where NIRCam's amplifiers meet, each F322W2 visit against another star on the same detector columns.

A level c taken off one amplifier by mistake gives a flux step -c/F and a depth step +c/F; a response that bends with flux gives both the same sign."""
import glob
import numpy as np
import h5py
D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
V = ["WASP-107b", "WASP-39b", "WASP-80b", "GJ3470b", "HD189733b", "HD209458b"]
S = {}
for v in V:
    f = h5py.File(sorted(glob.glob(D + v + "_F322W2/nrcalong/Stage3/*/*/*SpecData.h5"))[-1])
    y, x, w = f["optspec"][:].astype(float), f["x"][:], f["wave_1d"][:]
    n = len(y)
    s = np.nanmedian(np.r_[y[n // 12:n // 6], y[-n // 8:]], 0)
    S[v] = dict(zip(x.astype(int), s))
    q = np.nanmedian(s)
    print(v, y.shape, "x", x[0], x[-1], "wl at 512, 1024: %.4f %.4f" % tuple(np.interp([512, 1024], x, w)), "median counts per column per integration %.0f" % q)
xs = np.array(sorted(set.intersection(*[set(S[v]) for v in V])))
M = np.array([[S[v][k] for k in xs] for v in V])
def step(r, edge, half, deg):
    k = (abs(xs - edge + 0.5) < half) & np.isfinite(r)
    u = (xs[k] - edge) / half
    A = np.array([u**i for i in range(deg + 1)] + [xs[k] >= edge], float).T
    y = r[k]
    for _ in range(4):
        b, *_ = np.linalg.lstsq(A, y, rcond=None); z = y - A @ b; g = abs(z) < 4 * 1.483 * np.median(abs(z)); A, y = A[g], y[g]
    C = np.linalg.inv(A.T @ A) * (y - A @ np.linalg.lstsq(A, y, rcond=None)[0]).var()
    return 100 * b[-1], 100 * C[-1, -1]**.5
for ref in ("HD209458b", "HD189733b"):
    for edge in (512, 1024, 768, 1280):
        print("log ratio to", ref, "at column", edge)
        for v in V:
            if v == ref: continue
            r = np.log(M[V.index(v)] / M[V.index(ref)])
            print("   %-10s" % v, "  ".join("half %d deg %d: %+.2f+-%.2f %%" % ((h, d) + step(r, edge, h, d)) for h, d in ((40, 1), (80, 2), (150, 3))))
