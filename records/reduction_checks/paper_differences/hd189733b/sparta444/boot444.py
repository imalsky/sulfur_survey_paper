"""Paired change of the F444W spectrum between a SPARTA-format pickle and production (or a second pickle).

On the integrations both keep (SPARTA's bad_rows, production start trim >= 660, finite production flux), each bin's
normalised light-curve difference D = f_a / median - f_b / median is regressed on [transit template, 1, t,
exp(-dt/tau), y (production centroid)]; the template coefficient is the paired depth change (ppm). Error: moving-
block bootstrap of the residuals, blocks of BLOCK integrations, the same blocks in every bin. Template: batman at
Zhang's orbit, Stagger limb darkening. Against a second pickle, a column is used only if it is nonzero in both.
Slope weights 1/sigma_bar; mean is the plain mean of the bin changes.
usage: boot444.py PKL [NBOOT] [BLOCK] [TAU] [REF_PKL]   writes sparta444/boot_<tag>.csv and boot_bins_<tag>.csv
"""
import pickle
import sys

import batman
import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1/sparta444")
from score444 import ORB_Z, S, bins, f4  # noqa: E402


def template(t, u, depth=0.0242):
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = ORB_Z["t0"], f4.PER, ORB_Z["a"], ORB_Z["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    p.rp = np.sqrt(depth)
    m = batman.TransitModel(p, t)
    f1 = m.light_curve(p)
    p.rp = np.sqrt(depth + 1e-4)
    return (m.light_curve(p) - f1) / 1e-4 * 1e-6


def stats(w, d, sig):
    return np.polyfit(w - w.mean(), d, 1, w=1 / sig)[0], d.mean()


def main():
    pkl = sys.argv[1]
    nboot = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
    block = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    tau = float(sys.argv[4]) if len(sys.argv) > 4 else 0.2
    ref = sys.argv[5] if len(sys.argv) > 5 else None
    name = pkl.split("/")[-1][:-4]
    tag = f"{name}_vs_{ref.split('/')[-1][:-4] if ref else 'production'}_tau{tau}"
    base, wlo, whi, u_stag = bins()
    wmid, sig = base.wave.to_numpy(), base.sigma_bar.to_numpy()
    with open(pkl, "rb") as fh:
        A = pickle.load(fh)
    sidx = np.flatnonzero(np.logical_not(A["bad_rows"]))
    import xarray as xr
    d = xr.open_dataset(f4.lcfile())
    t_all = d.time.values - f4.TIME_OFFSET
    pflux = d.data.values.copy()
    pflux[d.mask.values] = np.nan
    ypos = d.centroid_y.values
    d.close()
    assert len(t_all) == len(A["uncut_times"]), (len(t_all), len(A["uncut_times"]))
    dtm = np.max(np.abs(t_all - (np.asarray(A["uncut_times"]) - f4.TIME_OFFSET))) * 86400
    print(f"max time difference production - pickle: {dtm:.3f} s", flush=True)
    good = np.zeros(len(t_all), bool)
    good[sidx] = True
    good[: f4.CLIP] = False
    for ib in range(len(wlo)):
        good &= np.isfinite(pflux[ib])
    rows = np.searchsorted(sidx, np.flatnonzero(good))
    t = t_all[good]
    n = len(t)
    wave = np.asarray(A["wavelengths"])
    da = np.asarray(A["data"])[rows]
    used = np.any(da != 0.0, axis=0)
    if ref is not None:
        with open(ref, "rb") as fh:
            B = pickle.load(fh)
        assert np.array_equal(B["bad_rows"], A["bad_rows"])
        db = np.asarray(B["data"])[rows]
        used &= np.any(db != 0.0, axis=0)
    dt = t - t[0]
    y = ypos[good]
    D, X = np.empty((len(wlo), n)), []
    for ib in range(len(wlo)):
        c = (wave >= wlo[ib]) & (wave < whi[ib]) & used
        fa = da[:, c].sum(axis=1)
        fb = db[:, c].sum(axis=1) if ref is not None else pflux[ib][good]
        D[ib] = fa / np.median(fa) - fb / np.median(fb)
        X.append(np.column_stack([template(t, u_stag[ib]), np.ones(n), dt - dt.mean(), np.exp(-dt / tau),
                                  (y - y.mean()) / y.std()]))
    beta = [np.linalg.lstsq(X[i], D[i], rcond=None)[0] for i in range(len(wlo))]
    R = np.array([D[i] - X[i] @ beta[i] for i in range(len(wlo))])
    rss = float(np.sum(R**2))
    d0 = np.array([b[0] for b in beta])
    sl0, mn0 = stats(wmid, d0, sig)
    rng = np.random.default_rng(1)
    nb = int(np.ceil(n / block))
    pinv = [np.linalg.pinv(X[i])[0] for i in range(len(wlo))]
    bs = np.empty((nboot, 2))
    for k in range(nboot):
        st = rng.integers(0, n - block + 1, nb)
        ii = (st[:, None] + np.arange(block)[None, :]).ravel()[:n]
        dk = np.array([pinv[i] @ (X[i] @ beta[i] + R[i, ii]) for i in range(len(wlo))])
        bs[k] = stats(wmid, dk, sig)
    e = bs.std(axis=0)
    out = pd.DataFrame([{"n_int": n, "slope": sl0, "slope_err": e[0], "mean": mn0, "mean_err": e[1], "rss": rss,
                         "nboot": nboot, "block": block, "tau": tau}])
    out.to_csv(f"{S}/boot_{tag}.csv", index=False)
    pd.DataFrame({"wave": wmid, "d_paired_linear": d0}).to_csv(f"{S}/boot_bins_{tag}.csv", index=False)
    print(tag)
    print(out.round(3).to_string())
    print(np.round(d0, 1))


if __name__ == "__main__":
    main()
