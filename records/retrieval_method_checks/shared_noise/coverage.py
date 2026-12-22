"""Coverage of the slope and band depths on simulated light curves, with the diagonal errors and with the matrix.

    python coverage.py GROUP NOISE N_SIM OUT.npz

Each simulated visit is the fitted curves plus noise made from the real residuals; the whole recipe (refit, residuals,
bootstrap, shrinkage) is then repeated on it, so the matrix is estimated from the simulated data, not known.
NOISE: block<minutes> resamples the residuals in blocks; phase gives every bin the same random Fourier phases, which
keeps all auto- and cross-spectra; ou<minutes> is white noise per bin plus one shared Ornstein-Uhlenbeck series whose
size is set so the refitted residuals have the real visit's mean covariance between bins at lags of 5-15 min;
drift<minutes> is that fast noise plus two shared Ornstein-Uhlenbeck series, one flat and one linear in wavelength,
sized so the fake dips' offsets and slopes scatter as the real visit's do: the slow noise the residuals do not show.
"""

import sys

import numpy as np

import lib

EST_MIN = (5, 15, 30)  # block lengths of the estimated matrix, min
KINDS = ("fast0.5",)  # lib.regularised; "+slope" is SlowSlope.widen with the visit's own fake dips
N_BOOT = 1000
SLOW_MIN = 30.0  # correlation time assumed for the slow noise, min


def templates(group, wl):
    """Return the amplitudes tested: name -> template on the bins."""
    g = lambda c, s: np.exp(-0.5 * ((wl - c) / s) ** 2)  # noqa: E731
    t = {"slope": wl - wl.mean()}
    if group == "F444W":
        t |= {"CO2 4.3": g(4.3, 0.08), "SO2 4.05": g(4.05, 0.05), "CO 4.6": g(4.65, 0.12)}
    else:
        t |= {"H2O 2.7": g(2.7, 0.15), "CH4 3.35": g(3.35, 0.10), "H2S 3.78": g(3.78, 0.08)}
    return t


def gls(C, t, y, slope):
    """Return the amplitude of template ``t`` and its stated sd, with a free offset (and slope if asked)."""
    cols = [t, np.ones_like(t)] + ([np.linspace(-1, 1, len(t))] if slope else [])
    A = np.stack(cols, axis=1)
    CiA = np.linalg.solve(C, A)
    N = np.linalg.inv(A.T @ CiA)
    return (N @ CiA.T @ y)[0], np.sqrt(N[0, 0])


def lag_cov(res, dt, lo=5.0, hi=15.0):
    """Return the mean covariance between different bins of standardised residuals at lags lo to hi, min."""
    x = res / res.std(axis=1, keepdims=True)
    tot = x.sum(axis=0)
    n = len(x)
    out = []
    for k in range(int(lo / dt), int(hi / dt) + 1):
        out.append(((tot[k:] * tot[:-k]).mean() - (x[:, k:] * x[:, :-k]).mean(axis=1).sum()) / (n * (n - 1)))
    return np.mean(out)


def make_noise(kind, d, truth, res, rng):
    """Return a function giving one noise realisation [n_bin, n_t]."""
    nt = len(d.t)
    if kind.startswith("block"):
        b = max(1, round(float(kind[5:]) / d.cad_min))
        return lambda: res[:, lib.block_index(d, b, rng)]
    if kind == "phase":
        f = np.fft.rfft(res, axis=1)

        def draw():
            ph = np.exp(2j * np.pi * rng.random(f.shape[1]))
            ph[0] = 1.0
            if nt % 2 == 0:
                ph[-1] = rng.choice([-1.0, 1.0])
            return np.fft.irfft(f * ph, nt, axis=1)

        return draw
    tau = float(kind[2:]) / d.cad_min
    a = np.exp(-1.0 / tau)
    # white part: the full zero-lag covariance between bins, so the fast shared noise stays
    L = np.linalg.cholesky(np.cov(res) + 1e-14 * np.eye(len(res)))
    sd = res.std(axis=1)

    def ou():
        e = rng.standard_normal(nt)
        x = np.empty(nt)
        x[0] = e[0]
        for k in range(1, nt):
            x[k] = a * x[k - 1] + np.sqrt(1 - a * a) * e[k]
        return x

    target = lag_cov(res, d.cad_min)
    k_white = np.abs(lib.R1_GRID - float(d.epf["r1"])).argmin()

    def refit_res(n):
        return n - np.einsum("ijt,ij->it", d.Q[:, k_white], np.einsum("ijt,it->ij", d.Q[:, k_white], n))

    # the slow part's share of the shared variance, by the residuals' own lag covariance
    unit = np.mean([lag_cov(refit_res(L @ rng.standard_normal(res.shape) + sd[:, None] * ou()), d.cad_min) * 2 for _ in range(200)])
    amp = np.sqrt(max(target, 0.0) / unit)
    print(f"{d.group} {kind}: target lag covariance {target:.4f}, shared slow series {amp:.3f} of a point's sd", flush=True)
    return lambda: L @ rng.standard_normal(res.shape) + amp * sd[:, None] * ou()


def make_drift(kind, d, truth, res, filters, rng):
    """Return a function giving fast noise plus flat and sloped slow noise, matched to the fake dips."""
    nt = len(d.t)
    K = lib.slow_kernel(d, float(kind[5:]))
    LK = np.linalg.cholesky(K)
    S = np.cov(res)
    L = np.linalg.cholesky(S)
    line = d.wl - d.wl.mean()
    need = {"flat": [], "slope": []}
    for P in filters:
        err = np.sqrt((P**2).sum(axis=1)) * d.sd_white
        W = err**-2.0
        y = np.einsum("it,it->i", P, res)
        fast = S * (P @ P.T)
        slow = np.einsum("it,it->i", P @ K, P).mean()
        for name, h in (("flat", W / W.sum()), ("slope", lib.slope_filter(d.wl, err))):
            white = h**2 @ err**2
            need[name].append(((h @ y) ** 2 / white, h @ fast @ h / white, slow / white))
    amp = {}
    for name, v in need.items():
        seen, fast, slow = np.mean(v, axis=0)
        amp[name] = np.sqrt(max(0.0, (seen - fast) / slow))
    print(f"{d.group} {kind}: slow flat noise {amp['flat'] * 1e6:.0f} ppm, slow slope noise {amp['slope'] * 1e6:.0f} ppm/um", flush=True)

    def draw():
        slow = amp["flat"] * (LK @ rng.standard_normal(nt)) + np.outer(line, amp["slope"] * (LK @ rng.standard_normal(nt)))
        return L @ rng.standard_normal(res.shape) + slow

    return draw


def main():
    group, kind, n_sim, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    rng = np.random.default_rng([ord(c) for c in group + kind])
    d = lib.load(group)
    tab, row = lib.survey_table(group, d.lo, d.hi)
    use = np.flatnonzero(row >= 0)
    for k in ("lo", "hi", "wl", "F", "ld", "sd_white"):
        setattr(d, k, getattr(d, k)[use])
    lib.linear_fits(d, tab["rp/rs"].values[row[use]] ** 2)
    truth, res = lib.ramp_truth(d)
    k_white = np.abs(lib.R1_GRID - float(d.epf["r1"])).argmin()
    depth_true = np.einsum("it,it->i", d.P[:, k_white], truth)
    filters, used = lib.fake_dips(d)
    print(f"{group}: fake dips at {used} transit durations, slope excess {lib.slope_excess(d, filters, d.F):.2f}", flush=True)
    draw = make_drift(kind, d, truth, res, filters, rng) if kind.startswith("drift") else make_noise(kind, d, truth, res, rng)
    excess = np.empty(n_sim)
    slow = lib.SlowSlope(d, truth, lib.fit(d, d.F, d.sd_white)[1], SLOW_MIN, rng)
    print(f"{group}: slow slope size {np.sqrt(slow.size2(res, np.cov(res))) * 1e6:.0f} ppm/um, on the real depths {np.sqrt(slow.size2(res, np.cov(res)) * slow.response) * 1e6:.1f} ppm/um", flush=True)
    T = templates(group, d.wl)
    names = list(T)
    # [sim, template, slope free or not, matrix, (error / stated sd, stated sd, error)]
    mats = ["diag"] + ["corr_fast", "boot_fast"]
    mats += [f"{v}{m}_{k}" for v in ("corr", "boot") for m in EST_MIN for q in KINDS for k in (q, q + "+slope")]
    rec = np.empty((n_sim, len(names), 2, len(mats), 2))
    chi2 = np.empty((n_sim, len(mats)))  # per degree of freedom, a free offset taken out
    for s in range(n_sim):
        F = truth + draw()
        m, sq, _ = lib.fit(d, F, d.sd_white)
        c = np.einsum("ijt,it->ij", d.Q[:, k_white], F)
        tr = np.einsum("ijt,ij->it", d.Q[:, k_white], c)
        excess[s] = lib.slope_excess(d, filters, F)
        size2 = slow.size2(F - tr, np.cov(F - tr))
        cov = {"diag": np.diag(sq**2)}
        fast = np.cov(lib.bootstrap(d, tr, F - tr, d.sd_white, 0.0, N_BOOT, rng).T)
        cov["corr_fast"], cov["boot_fast"] = lib.corr(fast) * np.outer(sq, sq), fast
        for minutes in EST_MIN:
            C = np.cov(lib.bootstrap(d, tr, F - tr, d.sd_white, minutes, N_BOOT, rng).T)
            for reg in KINDS:
                Cr = lib.regularised(C, fast, reg)
                cov[f"corr{minutes}_{reg}"] = lib.corr(Cr) * np.outer(sq, sq)
                cov[f"boot{minutes}_{reg}"] = Cr
                Cw = slow.widen(Cr, fast, sq, size2)
                cov[f"boot{minutes}_{reg}+slope"] = Cw
                cov[f"corr{minutes}_{reg}+slope"] = lib.corr(Cw) * np.outer(sq, sq)
        y = (m - depth_true) * lib.PPM
        for k, key in enumerate(mats):
            V = np.linalg.solve(np.linalg.cholesky(cov[key] * lib.PPM**2), np.stack([y, np.ones_like(y)], axis=1))
            chi2[s, k] = (V[:, 0] @ V[:, 0] - (V[:, 0] @ V[:, 1]) ** 2 / (V[:, 1] @ V[:, 1])) / (len(y) - 1)
        for j, n in enumerate(names):
            for q in (0, 1):
                if n == "slope" and q:
                    rec[s, j, q] = np.nan
                    continue
                for k, key in enumerate(mats):
                    rec[s, j, q, k] = gls(cov[key] * lib.PPM**2, T[n], y, bool(q))
    np.savez(out, rec=rec, chi2=chi2, excess=excess, names=names, mats=mats)
    print("done", out, flush=True)


if __name__ == "__main__":
    main()
