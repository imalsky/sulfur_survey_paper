"""Paired error of SPARTA minus production on HD 189733b F322W2 (slope, step at 3.05 um, mean).

Linear paired estimate: on the integrations both keep (trim 879, Zhang's spot phases out), each bin's normalised
light-curve difference D = f_sparta / median - f_prod / median is regressed on [transit template, 1, t, exp(-dt/tau),
y]; the template coefficient is the paired depth change. Error: moving-block bootstrap of the regression residuals,
blocks of BLOCK integrations, the same blocks in every bin. The template is batman at Zhang's orbit with Stagger
limb darkening, scaled to dDepth (ppm).
usage: boot_sparta.py PKL [NBOOT] [BLOCK]   writes sparta_run/boot_sparta_{tag}.csv
"""
import pickle
import sys

import batman
import numpy as np
import pandas as pd

H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HD189733b_checks/f322w2_slope"
O = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item1"
sys.path.insert(0, H)
sys.path.insert(0, O)
from fitlib322 import ORBIT, PER, TIME_OFFSET, TRIM, load  # noqa: E402
from fit322 import stats  # noqa: E402

A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
INC_Z = float(np.degrees(np.arccos(B_Z / A_Z)))
WIN_Z = (ORBIT["t0"] - 0.000519 * PER, ORBIT["t0"] + 0.00695 * PER)


def template(t, u, depth=0.0244):
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = ORBIT["t0"], PER, A_Z, INC_Z, 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(u)
    p.rp = np.sqrt(depth)
    m = batman.TransitModel(p, t)
    f1 = m.light_curve(p)
    p.rp = np.sqrt(depth + 1e-4)
    f2 = m.light_curve(p)
    return (f2 - f1) / 1e-4 * 1e-6  # flux change per ppm of depth


def main():
    pkl = sys.argv[1]
    nboot = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    block = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    tau = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    usex = len(sys.argv) > 5 and sys.argv[5] == "x"
    ref = sys.argv[6] if len(sys.argv) > 6 else None
    tag = f"tau{tau}{'_x' if usex else ''}"
    if ref is not None:
        tag = f"{pkl.split('/')[-1][:-4]}_vs_{ref.split('/')[-1][:-4]}_{tag}"
    base = pd.read_csv(f"{H}/logs/s1_baseline.csv")
    ld = pd.read_csv(f"{H}/logs/s2_ld.csv")
    wlo, whi, sig = base.wave_low.values, base.wave_hi.values, base.sigma_bar.values
    wmid = 0.5 * (wlo + whi)
    u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
    with open(pkl, "rb") as fh:
        S = pickle.load(fh)
    sidx = np.flatnonzero(np.logical_not(S["bad_rows"]))
    P = load(trim=0, spot_int=None)
    assert len(P["t_all"]) == len(S["uncut_times"]), (len(P["t_all"]), len(S["uncut_times"]))
    dtm = np.max(np.abs(P["t_all"] - (np.asarray(S["uncut_times"]) - TIME_OFFSET))) * 86400
    print(f"max time difference production - SPARTA: {dtm:.3f} s")
    t_all = P["t_all"]
    if ref is not None:
        with open(ref, "rb") as fh:
            R0 = pickle.load(fh)
        assert np.array_equal(R0["bad_rows"], S["bad_rows"])
    good = np.zeros(len(t_all), bool)
    good[sidx] = True
    good[:TRIM] = False
    good &= np.logical_not((t_all >= WIN_Z[0]) & (t_all <= WIN_Z[1]))
    for ib in range(len(wlo)):
        good &= np.isfinite(P["flux"][ib])
    rows_s = np.searchsorted(sidx, np.flatnonzero(good))
    t = t_all[good]
    n = len(t)
    wave = np.asarray(S["wavelengths"])
    data = np.asarray(S["data"])
    dt = t - t[0]
    D = np.empty((len(wlo), n))
    X = []
    for ib in range(len(wlo)):
        c = (wave >= wlo[ib]) & (wave < whi[ib])
        fs = data[rows_s][:, c].sum(axis=1)
        fp = P["flux"][ib][good]
        if ref is not None:
            fp = np.asarray(R0["data"])[rows_s][:, c].sum(axis=1)
        D[ib] = fs / np.median(fs) - fp / np.median(fp)
        y = P["ypos"][good]
        cols = [template(t, u_stag[ib]), np.ones(n), dt - dt.mean(), np.exp(-dt / tau), (y - y.mean()) / y.std()]
        if usex:
            xs = np.asarray(S["x"])[rows_s]
            cols.append((xs - xs.mean()) / xs.std())
        X.append(np.column_stack(cols))
    beta = [np.linalg.lstsq(X[i], D[i], rcond=None)[0] for i in range(len(wlo))]
    chi2 = sum(float(np.sum((D[i] - X[i] @ beta[i]) ** 2)) for i in range(len(wlo)))
    print(f"tau {tau} summed residual sum of squares of the paired difference: {chi2:.6e}")
    d0 = np.array([b[0] for b in beta])
    R = np.array([D[i] - X[i] @ beta[i] for i in range(len(wlo))])
    sl0, st0 = stats(wmid, d0, sig)
    rng = np.random.default_rng(1)
    nb = int(np.ceil(n / block))
    pinv = [np.linalg.pinv(X[i])[0] for i in range(len(wlo))]
    bs = np.empty((nboot, 3))
    for k in range(nboot):
        starts = rng.integers(0, n - block + 1, nb)
        ii = (starts[:, None] + np.arange(block)[None, :]).ravel()[:n]
        dk = np.array([pinv[i] @ (X[i] @ beta[i] + R[i, ii]) for i in range(len(wlo))])
        s1, s2 = stats(wmid, dk, sig)
        bs[k] = (s1, s2, dk.mean())
    e = bs.std(axis=0)
    out = pd.DataFrame([{"n_int": n, "slope": sl0, "slope_err": e[0], "step": st0, "step_err": e[1],
                         "mean": d0.mean(), "mean_err": e[2], "nboot": nboot, "block": block, "tau": tau, "x": usex}])
    out.to_csv(f"{O}/sparta_run/boot_sparta_{tag}.csv", index=False)
    pd.DataFrame({"wave": wmid, "d_paired_linear": d0}).to_csv(f"{O}/sparta_run/boot_sparta_bins_{tag}.csv", index=False)
    print(out.round(2).to_string())
    print(np.round(d0, 1))


if __name__ == "__main__":
    main()
