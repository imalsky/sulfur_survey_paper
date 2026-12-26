"""MIRI transit depth by reading pair on the raw ramps of the five visits.

usage, from the survey folder: python <this file> > miri_by_reading.log   (Eureka! python)
Counts added early in the ramp that dim less than the star give a pair the depth D (1 - s e), with e its measured excess
rate. D and s are fitted, and the depth with the pipeline's ramp weights is compared with D.
"""

import sys, numpy as np

sys.path[:0] = ["records/reduction_checks/miri_settling", "code/reduction_pipeline"]
import extra_errors as X
import lib
from multiprocessing import Pool


def go(v):
    """The report of one visit."""
    L = lib.load(v)
    o = L["orb"]
    o["t0"] += np.round((np.median(L["t"]) - o["t0"]) / o["per"]) * o["per"]
    q = np.load(f"/scratch/imalsky/unknowns/bfe/{v}_rows.npz")
    ap, tr = q["ap"], q["t"]
    tr = tr - (2400000.5 if tr[0] > 2e6 else 0)
    n, G = ap.shape[0], ap.shape[1] - 1
    wr = np.load("records/reduction_checks/miri_count_rate/mean_ramps.npz")["wl/" + v]
    p = lib.batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = (
        o["t0"],
        o["per"],
        float(np.sqrt(np.median(L["depth_sci"]))),
        o["a"],
        o["inc"],
        o["ecc"],
        o["w"],
    )
    p.limb_dark, p.u = "quadratic", list(L["ldw"])
    sh = (
        1 - lib.batman.TransitModel(p, tr, supersample_factor=3, exp_time=np.median(np.diff(tr))).light_curve(p)
    ) / p.rp**2
    u = tr - tr[0]
    keep = u > max(30 / 1440, 0 if v in ("WASP-39b", "HAT-P-12b") else 0.05)
    ix = np.arange(n)
    for a, b in L["clip"]:
        if a != 0:
            keep &= np.logical_not((ix >= a) & (ix < b))
    A = (
        np.c_[np.ones(n), u - u.mean(), np.exp(-u * 20), np.exp(-u * 60), -sh]
        if v != "HD209458b"
        else np.c_[np.ones(n), u - u.mean(), np.exp(-u * 20), -sh]
    )
    out = [f"== {v}: {G} pairs, {n} integrations"]
    oot = sh < 1e-6

    def dep(y):
        k = keep & np.isfinite(y)
        for _ in range(4):
            c = np.linalg.lstsq(A[k], y[k], rcond=None)[0]
            r = y - A @ c
            k = keep & (abs(r) < 4 * 1.4826 * np.median(abs(r[k])))
        C = np.linalg.pinv(A[k].T @ A[k]) * r[k].var()
        return c[-1] / c[0] * 1e6, C[-1, -1] ** 0.5 / c[0] * 1e6, c[0]

    m = G - 1
    rd = np.arange(m) - (m - 1) / 2
    c = np.abs(rd) ** X.RAMP_WEIGHT_POWER * rd
    c /= c @ rd  # readings 1..G-1 (first and last dropped)
    for lo, hi in ((5, 6), (6, 7), (7, 8.5), (8.5, 10), (5, 10)):
        g = (wr >= lo) & (wr < hi)
        S = np.nansum(ap[:, :, g], 2).astype(float)
        d = np.diff(S, axis=1)
        edges = (
            np.unique(np.r_[np.arange(0, min(8, G - 1)), np.round(np.geomspace(8, G - 1, 6)).astype(int)])
            if G > 12
            else np.arange(0, G)
        )
        z = []
        e = []
        f = np.median(d[oot], 0)
        late = f[max(G // 2, 12) : G - 1].mean() if G > 24 else f[-2]
        for a, b in zip(edges[:-1], edges[1:]):
            z.append(dep(d[:, a:b].sum(1)))
            e.append(f[a:b].mean() / late - 1)
        z, e = np.array(z), np.array(e)
        w = z[:, 1] ** -2
        pipe = dep(S[:, 1:G] @ c)
        M = np.c_[np.ones(len(e)), -e]
        k = np.ones(len(e), bool)
        C = np.linalg.inv(M[k].T @ (M[k] * w[k, None]))
        b = C @ (M[k].T @ (z[k, 0] * w[k]))
        D, s = b[0], b[1] / b[0]
        r = z[:, 0] - M @ b
        out.append(
            f"  {lo}-{hi} um: pipeline-weighted {pipe[0]:.0f}+-{pipe[1]:.0f};"
            f" free of the extra counts {D:.0f}+-{C[0, 0] ** 0.5:.0f} (pipeline {(pipe[0] / D - 1) * 100:+.2f} %),"
            f" part that does not dim {s:.2f}+-{C[1, 1] ** 0.5 / D:.2f}, chi2 {(r**2 * w).sum():.1f}/{len(e) - 2}\n"
            f"      excess % {' '.join(f'{100 * x:.1f}' for x in e)}\n"
            f"      depth %  {' '.join(f'{100 * (x / D - 1):+.1f}' for x in z[:, 0])}"
            f" +- {100 * np.median(z[:, 1]) / D:.1f}"
        )
    return "\n".join(out)


if __name__ == "__main__":
    with Pool(3) as p:
        for r in p.imap(go, ["WASP-107b", "WASP-80b", "HD209458b", "WASP-39b", "HAT-P-12b"]):
            print(r, flush=True)
