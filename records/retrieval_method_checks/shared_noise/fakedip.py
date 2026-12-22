"""Fake-dip test: does the matrix hold the slow drifts that the transit fit absorbs and so removes from its residuals?

One extra transit-shaped dip, shifted by k transit durations, is fitted beside the real transit in every bin. Its true
depth is zero, so its spectrum is a sample of the noise that reaches a depth. It is compared with the white errors and
with the production recipe (blocks of the production fit's residuals), both propagated through the dip's own design.
The ramp rate is fixed at the white-light value.
"""

import copy

import numpy as np

import lib
from coverage import SLOW_MIN, templates

SHIFTS = (-1.4, -1.2, -1.0, -0.8, -0.6, -0.4, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6)
MIN_WHITE_RATIO = 2.5  # a shift is used where the dip's white error is under this many times the real transit's
KIND, MINUTES, N_BOOT = "fast0.5", (5, 15, 30), 4000


def shape(d, i, depth, shift):
    """Return the transit shape (model - 1) / depth centred ``shift`` days late; its amplitude is a depth."""
    e = copy.copy(d)
    e.epf = dict(d.epf, t0=str(float(d.epf["t0"]) + shift))
    return (lib.transit(e, i, depth) - 1.0) / depth


def detector(g):
    d = lib.load(g)
    tab, row = lib.survey_table(g, d.lo, d.hi)
    use = np.flatnonzero(row >= 0)
    for k in ("lo", "hi", "wl", "F", "ld", "sd_white"):
        setattr(d, k, getattr(d, k)[use])
    depth = tab["rp/rs"].values[row[use]] ** 2
    lib.linear_fits(d, depth)
    truth, res = lib.ramp_truth(d)
    nb = len(use)
    dt, r1 = d.t - d.t0_start, float(d.epf["r1"])
    dur = np.ptp(d.t_int.ravel()[shape_fine(d, depth) < -0.01])
    T = templates(g, d.wl)
    print(f"\n{g}: transit {dur * 24:.2f} h, {nb} bins")
    print("shift  err/real | quoted: bin scatter, z(" + ", ".join(T) + ") | " + " | ".join(f"{KIND} {m} min: same" for m in MINUTES) + " | 5 min + slope: same")
    rows = []
    slow = lib.SlowSlope(d, truth, res.std(axis=1), SLOW_MIN, np.random.default_rng(1), n_mc=2)
    size2, K = slow.size2(res, np.cov(res)), lib.slow_kernel(d, SLOW_MIN)
    base_err = None
    for k in (0.0, *SHIFTS):
        P = np.empty((nb, len(d.t)))
        y = np.empty(nb)
        for i in range(nb):
            f0 = d.f0[i]
            real = (lib.transit(d, i, depth[i] + lib.DEPTH_STEP) - f0) / lib.DEPTH_STEP
            cols = [f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-r1 * dt), real]
            if k:
                cols.append(shape(d, i, depth[i], k * dur))
            X = np.stack(cols, axis=1)
            P[i] = np.linalg.pinv(X)[-1]
            y[i] = P[i] @ d.F[i]
        err = np.sqrt((P**2).sum(axis=1)) * d.sd_white
        if k == 0.0:
            base_err = np.median(err)
            continue
        if np.median(err) > MIN_WHITE_RATIO * base_err:
            continue
        rng = np.random.default_rng(3)
        C = {"quoted": np.diag(err**2)}
        boot = {}
        for m in (0.0, *MINUTES):
            b = max(1, round(m / d.cad_min))
            B = np.stack([np.einsum("it,it->i", P, res[:, lib.block_index(d, b, rng)]) for _ in range(N_BOOT)])
            boot[m] = np.cov(B.T)
        for m in MINUTES:
            C[m] = lib.regularised(boot[m], boot[0.0], KIND)
        h = lib.slope_filter(d.wl, err)
        response = np.einsum("it,it->i", P @ K, P).mean()
        missing = max(0.0, h @ boot[0.0] @ h + size2 * response - h @ C[5] @ h)
        C["5 min + slope"] = C[5] + missing * np.outer(d.wl - d.wl.mean(), d.wl - d.wl.mean())
        z = {}
        W = err**-2.0
        for name, c in C.items():
            u = np.linalg.solve(np.linalg.cholesky(c), np.stack([y, np.ones(nb)], axis=1))
            chi2 = (u[:, 0] @ u[:, 0] - (u[:, 0] @ u[:, 1]) ** 2 / (u[:, 1] @ u[:, 1])) / (nb - 1)
            zs = []
            for t in T.values():  # the diagonal-weighted amplitude, judged by each matrix
                A = np.stack([t, np.ones(nb)], axis=1)
                H = np.linalg.solve(A.T @ (W[:, None] * A), A.T * W)[0]
                zs.append(H @ y / np.sqrt(H @ c @ H))
            z[name] = np.array([np.sqrt(chi2), *zs])
        rows.append([z[n] for n in C])
        print(f"{k:+.1f}T {np.median(err) / base_err:6.2f}  | " + " | ".join(" ".join(f"{v:+5.2f}" for v in z[n]) for n in C), flush=True)
    r = np.sqrt((np.array(rows) ** 2).mean(axis=0))
    print("rms over shifts | " + " | ".join(" ".join(f"{v:5.2f}" for v in x) for x in r))


def shape_fine(d, depth):
    """Return the unaveraged transit shape of the first bin at every kept integration."""
    e = copy.copy(d)
    e.t_int = d.t_int.reshape(-1, 1)
    return (lib.transit(e, 0, depth[0]) - 1.0) / depth[0]


if __name__ == "__main__":
    for g in lib.VISITS:
        detector(g)
