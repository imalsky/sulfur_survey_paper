"""Depth of every visit and detector with the limb-darkening strength and the orbit free, white light and band thirds.

usage: python free_limb_darkening.py > free_limb_darkening.log   (Eureka! python)
Light curves in 60 s means. The change of the depth says what the fixed coefficients and orbit cost.
"""

import glob, re, sys, numpy as np, xarray as xr, batman
from multiprocessing import Pool
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib

R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"


def load(top):
    """Light curves, fitted parameters, clipped integrations and baseline terms of one detector."""
    lc = sorted(glob.glob(top + "/Stage4_sci/*/*/*LCData.h5"))
    d = xr.open_dataset(lc[-1])
    s5 = sorted(glob.glob(top + "/Stage5_sci/chunk*/S5_*/ap*"))
    epf = lib.read_epf(glob.glob(s5[0] + "/S5_fit_par.epf")[0])
    ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
    c = re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M)
    clip = eval(c.group(1)) if c else []
    fn = re.search(r"^run_myfuncs\s+\[(.*?)\]", ecf, re.M).group(1)
    return d, epf, clip, fn


def go(top):
    """The report of one detector."""
    v = top.replace(R, "")
    out = []
    try:
        d, epf, clip, fn = load(top)
    except Exception as e:
        return f"{v}: {type(e).__name__} {e}"
    t = d.time.values.astype(float)
    per = epf["per"]
    t0 = epf["t0"] + (epf.get("time_offset", 0) or 0)
    t0 += np.round((np.median(t) - t0) / per) * per
    a0 = epf["a"] if "a" in epf else epf["ars"]
    b0 = a0 * np.cos(np.radians(epf["inc"]))
    wv = d.wavelength.values
    nm = [q for q in d if "exotic-ld_quad" in q and "white" not in q]
    ldn = nm[0]
    LD = d[ldn].values
    F = d.data.values.astype(float)
    E = d.err.values.astype(float)
    M = d.mask.values.astype(bool)
    F[M] = np.nan
    med = np.nanmedian(F, 1, keepdims=True)
    W = (med / np.nanmedian(E, 1, keepdims=True)) ** 2
    X = F / med
    good = np.isfinite(med[:, 0]) & np.isfinite(W[:, 0]) & np.isfinite(LD).all(1)
    ed = np.nanquantile(wv[good], [0, 1 / 3, 2 / 3, 1])
    sets = [("white", good)] + [
        (f"{ed[i]:.2f}-{ed[i + 1]:.2f}", good & (wv >= ed[i]) & (wv <= ed[i + 1])) for i in range(3)
    ]
    if d.sizes.get("time", 0) == 0:
        return v
    for tag, k in sets:
        x, w = X[k], W[k]
        ok = np.isfinite(x)
        y = np.nansum(np.where(ok, x, 0) * w, 0) / np.sum(ok * w, 0)
        keep = np.isfinite(y)
        ix = np.arange(len(t))
        for a, b in clip:
            keep &= np.logical_not((ix >= a) & (ix < (b if b is not None else len(t))))
        ld = (LD[k] * w).sum(0) / w.sum()
        dt = np.median(np.diff(t))
        n = max(1, int(round(60 / (dt * 86400))))
        T, Y = t[keep], y[keep]
        N = len(T) // n
        T, Y = T[: N * n].reshape(N, n).mean(1), np.nanmedian(Y[: N * n].reshape(N, n), 1)
        s = np.median(np.abs(np.diff(Y))) * 1.4826 / 2**0.5
        p = batman.TransitParams()
        p.per, p.ecc, p.w, p.limb_dark = per, 0.0, 90.0, "quadratic"
        p.t0, p.a, p.inc, p.rp, p.u = t0, a0, epf["inc"], 0.13, list(ld)
        bm = batman.TransitModel(p, T, supersample_factor=3, exp_time=n * dt)
        u = T - T[0]
        full = np.array([0.13, 1, 0, 0, 1, 0, 0, 0.0])
        sc = np.array([0.01, 0.001, 0.01, 0.001, 1, 30, 0.01, 0.05])

        def mod(z, r):
            p.rp = z[0]
            p.u = [ld[0] * z[4], ld[1] * z[4]]
            p.t0 = t0 + z[5] / 86400
            p.a = a0 * (1 + z[6])
            p.inc = np.degrees(np.arccos(min(1, max(0, b0 + z[7]) / p.a)))
            q = 1 + z[2] * (u - u.mean()) + (z[3] * np.exp(-r * u) if r else 0)
            return bm.light_curve(p) * q * z[1]

        rs = np.geomspace(5, 100, 7) if "ramp" in fn else [None]
        res = []
        for fr in ([], [4], [5, 6, 7], [4, 5, 6, 7]):
            on = np.array([0, 1, 2] + ([3] if rs[0] else []) + fr)
            best = None
            for r in rs:
                f = lambda z: (
                    (
                        Y
                        - mod(
                            np.where(np.isin(np.arange(8), on), 0, full)
                            + np.bincount(on, full[on] + (z - 1) * sc[on], 8),
                            r,
                        )
                    )
                    / s
                )
                q = least_squares(f, np.ones(len(on)), diff_step=1e-3)
                if best is None or q.cost < best.cost:
                    best = q
            c = np.sqrt(np.diag(np.linalg.pinv(best.jac.T @ best.jac))) * sc[on]
            z = full.copy()
            z[on] = full[on] + (best.x - 1) * sc[on]
            res.append((z, 2 * best.cost, dict(zip(on, c))))
        z0, c0, e0 = res[0]
        D = z0[0] ** 2 * 1e6
        z1, c1, e1 = res[1]
        z2, c2, e2 = res[2]
        z3, c3, e3 = res[3]
        out.append(
            f"{v:34s} {tag:10s} u {ld[0]:.3f} {ld[1]:.3f} depth {D:6.0f}+-{2e6 * z0[0] * e0[0]:.0f}"
            f" chi2 {c0:.0f}/{len(Y)} | LD strength {z1[4]:.3f}+-{e1[4]:.3f} dchi2 {c1 - c0:+.1f}"
            f" depth {1e6 * z1[0] ** 2 - D:+.0f} | orbit free: dchi2 {c2 - c0:+.1f} depth {1e6 * z2[0] ** 2 - D:+.0f}"
            f" dt {z2[5]:+.1f}+-{e2[5]:.1f} s | all: LD {z3[4]:.3f}+-{e3[4]:.3f}"
            f" depth {1e6 * z3[0] ** 2 - D:+.0f}+-{2e6 * z3[0] * e3[0]:.0f} dchi2 {c3 - c0:+.1f}"
        )
    return "\n".join(out)


if __name__ == "__main__":
    tops = sorted(q.replace("/Stage4_sci", "") for q in glob.glob(R + "*/*/Stage4_sci"))
    with Pool(8) as q:
        for r in q.imap(go, tops):
            print(r, flush=True)
