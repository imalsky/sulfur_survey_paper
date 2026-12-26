"""Rate and transit depth of each reading pair of the near-infrared visits, and the depth each of two laws implies.

usage, from the survey folder: python <this file> VISIT_DETECTOR ... > nir_by_reading.log
(Eureka! python; after nir_ramps.py)
Law 1: counts missing (or added) early in the ramp do not follow the star. Law 2: the rate depends on the charge held.
"""

import glob, re, sys, batman, numpy as np, xarray as xr

sys.path.insert(0, "records/reduction_checks/miri_settling")
import lib


def setup(tag):
    """Saved ramps of a visit, its design matrix (level, slope, curve, transit), integrations kept, transit shape."""
    v, det = tag.rsplit("_", 1)
    top = f"data/inhouse_reductions/{v}/{det}"
    q = np.load(f"/scratch/imalsky/unknowns/nir/{tag}.npz")
    s5 = sorted(glob.glob(top + "/Stage5_sci/chunk*/S5_*/ap*"))
    epf = lib.read_epf(glob.glob(s5[0] + "/S5_fit_par.epf")[0])
    ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
    c = re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M)
    clip = eval(c.group(1)) if c else []
    d = xr.open_dataset(sorted(glob.glob(top + "/Stage4_sci/*/*/*LCData.h5"))[-1])
    tm = d.time.values.astype(float)
    LD = d[[k for k in d if "exotic-ld_quad" in k and "white" not in k][0]].values
    f = np.nanmedian(d.data.values, 1)
    ld = np.nansum(LD * f[:, None], 0) / np.nansum(f)
    N = len(q["lin"])
    t = q["t"]
    t = tm if len(tm) == N else t - (2400000.5 if t[0] > 2e6 else 0)
    per = epf["per"]
    t0 = epf["t0"] + (epf.get("time_offset", 0) or 0)
    t0 += np.round((np.median(t) - t0) / per) * per
    a = epf["a"] if "a" in epf else epf["ars"]
    p = batman.TransitParams()
    p.per, p.ecc, p.w, p.limb_dark, p.t0, p.a, p.inc, p.u = per, 0.0, 90.0, "quadratic", t0, a, epf["inc"], list(ld)
    files = glob.glob(f"data/inhouse_reductions/{v}/spectrum/*R100.csv")
    files = [f for f in files if det.upper() in f.upper()] or files
    p.rp = float(np.nanmedian(np.loadtxt(files[0], delimiter=",", skiprows=1, usecols=4)))
    m = batman.TransitModel(p, t, supersample_factor=3, exp_time=np.median(np.diff(t)))
    sh = (1 - m.light_curve(p)) / p.rp**2
    u = (t - t.mean()) / np.ptp(t)
    keep = np.ones(N, bool)
    ix = np.arange(N)
    for x, y in clip:
        keep &= np.logical_not((ix >= x) & (ix < (y if y is not None else N)))
    return q, np.c_[np.ones(N), u, u**2, -sh], keep, sh


def dep(A, keep, y):
    """Depth and its error in ppm, and the level out of transit."""
    k = keep & np.isfinite(y)
    for _ in range(4):
        c = np.linalg.lstsq(A[k], y[k], rcond=None)[0]
        r = y - A @ c
        k = keep & (abs(r) < 4 * 1.4826 * np.median(abs(r[k])))
    C = np.linalg.inv(A[k].T @ A[k]) * r[k].var()
    return c[3] / c[0] * 1e6, C[3, 3] ** 0.5 / c[0] * 1e6, c[0]


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        q, A, keep, sh = setup(tag)
        good = np.flatnonzero(q["good"])
        L = q["lin"]
        G = L.shape[1]
        out = sh < 1e-6
        fl = np.median(L[out][:, :, good], 0).mean(0)
        sets = np.array_split(good[np.argsort(fl)], 3)
        print(
            "==",
            tag,
            "pairs",
            G,
            "columns",
            len(good),
            "peak level (DN) at the readings",
            np.round(q["level"][[0, -1]]),
        )
        W = L[:, :, good].astype(float).sum(2)
        D0 = dep(A, keep, W.sum(1))
        for nm, s in [("all", good)] + [(f"third {i + 1} by brightness", x) for i, x in enumerate(sets)]:
            Y = L[:, :, s].astype(float).sum(2)
            z = np.array([dep(A, keep, Y[:, j]) for j in range(G)])
            f = z[:, 2]
            late = f[G // 2 :].mean() if G > 5 else f[-1]
            e = (f / late - 1) * 100
            n = np.arange(G) + 1.0
            S = np.cumsum(f) - f / 2
            x = np.gradient(np.log(f), np.log(S)) * 100 if G > 2 else np.zeros(G)
            w = z[:, 1] ** -2
            Dm = (z[:, 0] * w).sum() / w.sum()
            dd = (z[:, 0] / Dm - 1) * 100
            ed = z[:, 1] / Dm * 100
            line = lambda v: " ".join(f"{a:+.2f}" for a in v)
            print(
                f" {nm}: DN per column per pair {late / len(s):.0f}, depth {Dm:.0f}+-{w.sum() ** -0.5:.0f}\n"
                f"    rate - late, %:  {line(e)}\n    depth - mean, %: {line(dd)}  +- {np.median(ed):.2f}"
            )
            ww = ed**-2
            res = {}
            for law, pr in (
                ("counts missing that do not follow the star", -e),
                ("nonlinearity with the charge", x),
            ):  # D_k = D (1 + pr)
                X = np.c_[np.ones(G), pr]
                C = np.linalg.pinv(X.T @ (X * ww[:, None]))
                b = C @ (X.T @ (dd * ww))
                r = dd - X @ b
                r1 = dd - pr
                c1 = (r1 * ww).sum() / ww.sum()
                print(
                    f"    {law}: strength {b[1]:.2f}+-{C[1, 1] ** 0.5:.2f}, chi2 {(r**2 * ww).sum():.1f};"
                    f" at strength 1 chi2 {((r1 - c1) ** 2 * ww).sum():.1f}, true depth {Dm * (1 + c1 / 100):.0f}"
                    f" = {c1:+.2f} % of the measured;"
                    f" flat chi2 {(dd**2 * ww).sum() - (dd * ww).sum() ** 2 / ww.sum():.1f}/{G - 1}"
                )
