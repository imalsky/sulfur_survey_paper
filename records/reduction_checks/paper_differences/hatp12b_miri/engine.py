"""Fitters for the HAT-P-12b MIRI slope test: production replica, CASCADe-documented parametric model, and the
CASCADe causal pixel model (CPM) built from CASCADe's own numerical routines.

CASCADe routines (ols, ridge, create_regularization_matrix, return_lambda_grid) are taken verbatim from the
cloned repository (commit 46f9845, version 1.2.14) by source extraction, so no part of the package is installed
and Ray is never started. The data-server and worker logic (design matrix, scaling, back-scaling, depth correction
K = I - W * corr, baseline normalisation) is re-written here from cpm_model.py lines 659-1010, 2058-2068,
2866-2990 and 3115-3240 of that commit.
"""
import ast
import glob
import json
import sys
import warnings
from collections.abc import Iterable

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.linalg import cholesky, solve_triangular, svd
from scipy.optimize import least_squares

WORK = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b"
sys.path.insert(0, WORK)
import lcs  # noqa: E402

CASCADE_SRC = ("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_pass_bar_traces/hatp12b_cascade/downloads/"
               "cascade_cpm_model_46f9845/cpm_model.py")  # gitlab.com/jbouwman/CASCADe master, commit 46f9845


def _load_cascade_functions():
    src = open(CASCADE_SRC).read()
    tree = ast.parse(src)
    want = {"ols", "ridge", "create_regularization_matrix", "return_lambda_grid"}
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in want]
    assert {n.name for n in nodes} == want
    ns = dict(np=np, cholesky=cholesky, solve_triangular=solve_triangular, svd=svd, Iterable=Iterable,
              warnings=warnings)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), CASCADE_SRC, "exec"), ns)
    return ns


CAS = _load_cascade_functions()

PAPER = lcs.PAPER
TOPV = f"{PAPER}/data/inhouse_reductions/HAT-P-12b_MIRI_LRS"
R1_GRID = np.geomspace(5.0, 100.0, 21)


def orbit():
    o = json.load(open(f"{TOPV}/orbit.json"))["detectors"]["mirimage"]
    return dict(t0=o["t0_bmjd"], per=3.2130598, a=o["a_rs"], inc=o["inc"], ecc=0.0, w=90.0)


def ld_for(wave):
    """Quadratic LD per bin centre: Stage 4 pub (25 bins) where the bin matches, else interpolated in wavelength."""
    d = xr.open_dataset(lcs.S4PUB)
    w4 = d.wavelength.values
    u = d["exotic-ld_quad"].values
    out = np.zeros((len(wave), 2))
    for i, w in enumerate(wave):
        j = np.argmin(np.abs(w4 - w))
        if abs(w4[j] - w) < 1e-3:
            out[i] = u[j]
        else:
            out[i] = [np.interp(w, w4, u[:, 0]), np.interp(w, w4, u[:, 1])]
    return out


def production_pub():
    """Production Stage 5 pub depths and errors (25 bins) from the emcee fit tables."""
    rows = []
    for f in glob.glob(f"{TOPV}/mirimage/Stage5_pub/chunk*/S5_*/ap*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.split("_ch")[-1].split(".")[0])
        rp = t.loc["rp", "50th"]
        erp = 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"])
        rows.append((ch, rp**2, 2 * rp * erp))
    rows.sort()
    assert [r[0] for r in rows] == list(range(25))
    return np.array([r[1] for r in rows]), np.array([r[2] for r in rows])


def cascade_pub():
    p = pd.read_csv(lcs.PINNED)
    rp = p["rp/rs"].to_numpy()
    return rp**2, 2 * rp * p["rp/rs_err_low"].to_numpy()


def transit(t, rp, u, orb):
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = orb["t0"], orb["per"], rp, orb["a"], orb["inc"], orb["ecc"], orb["w"]
    p.limb_dark, p.u = "quadratic", list(u)
    m = batman.TransitModel(p, t)
    return p, m


# ---------------------------------------------------------------- production replica (expramp x linear)
def fit_ramp(t, f, e, u, orb, grid=R1_GRID):
    """Least-squares copy of the production model, r1 profiled on the grid, likelihood x Laplace weighting
    (as records/reduction_checks/miri_settling/lib.py). t must be ordered as observed; ts from the first kept."""
    n = len(t)
    norm = np.median(f)
    f, e = f / norm, e / norm
    p, m = transit(t, 0.12, u, orb)
    tl, ts = t - t.mean(), t - t.min()

    def model(x, r1):
        p.rp = x[0]
        return m.light_curve(p) * (x[1] + x[2] * tl) * (1 + x[3] * np.exp(-r1 * ts))

    prof, x0 = [], [0.136, 1.0, 0.0, 0.0]
    for r1 in grid[::-1]:
        best = None
        for start in (x0, [x0[0], x0[1], x0[2], 0.0]):
            r = least_squares(lambda x: (f - model(x, r1)) / e, start, bounds=([0.01, 0.5, -1, -0.05],
                              [0.5, 1.5, 1, 0.05]), x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
            if best is None or np.sum(r.fun**2) < np.sum(best.fun**2) - 1e-9:
                best = r
        x0 = list(np.clip(best.x, [0.0101, 0.501, -0.999, -0.0499], [0.499, 1.499, 0.999, 0.0499]))
        prof.append((r1, best))
    prof = prof[::-1]
    chi2 = np.array([np.sum(r.fun**2) for _, r in prof])
    s2 = chi2.min() / (n - 5)
    covs = [np.linalg.inv(r.jac.T @ r.jac) for _, r in prof]
    logdet = np.array([np.linalg.slogdet(c * s2)[1] for c in covs])
    lw = -0.5 * (chi2 - chi2.min()) / s2 + 0.5 * logdet + np.log(grid)
    w = np.exp(lw - lw.max())
    w /= w.sum()
    rp = np.array([r.x[0] for _, r in prof])
    return float(np.sum(w * rp**2))


# ---------------------------------------------------------------- CASCADe-documented parametric model
def fit_param(t, f, e, u, orb, regs):
    """transit x (c0 + sum c_k reg_k): the parametric part of CASCADe's documented systematics model
    (time polynomial, trace position, FWHM), no exponential, fixed orbit and LD."""
    norm = np.median(f)
    f, e = f / norm, e / norm
    p, m = transit(t, 0.12, u, orb)
    R = np.column_stack([np.ones_like(t)] + list(regs))

    def resid(rp):
        p.rp = rp
        T = m.light_curve(p)
        A = R * T[:, None]
        c, *_ = np.linalg.lstsq(A / e[:, None], f / e, rcond=None)
        return (f - A @ c) / e

    r = least_squares(lambda x: resid(x[0]), [0.136], bounds=([0.05], [0.3]), xtol=1e-12, ftol=1e-12)
    return float(r.x[0] ** 2)


# ---------------------------------------------------------------- CASCADe causal pixel model
def cascade_lc_models(t, U, orb, rp_model):
    """CASCADe normalised light-curve models (exoplanet_tools.py batman_model.define_batman_model): positive in
    transit, (max - lc)/(max - min) x depth_lc / rp^2 per channel."""
    out = np.zeros((len(U), len(t)))
    for i, u in enumerate(U):
        p, m = transit(t, rp_model, u, orb)
        lc = m.light_curve(p)
        depth_lc = lc.max() - lc.min()
        out[i] = -1.0 * (lc - lc.max()) / np.min(lc - lc.max()) * (depth_lc / rp_model**2)
    return out


def standard_scale(X):
    """sklearn StandardScaler.fit_transform on X.T, returned with mean_ and scale_ (population std)."""
    mean = X.mean(axis=1)
    scale = X.std(axis=1)
    scale = np.where(scale == 0, 1.0, scale)
    return (X - mean[:, None]) / scale[:, None], mean, scale


def cpm(t, F, E, M, U, orb, add_regs, deltapix=7, lam=(1e-3, 1e6, 180), lamd=(1e-2, 1e7, 180),
        fit_index=None, alpha=None, criterium="gcv", rp_model=0.1365, regularize_dc=True, unreg_additional=False):
    """One CASCADe CPM fit. F, E, M: [nwave, ntime] flux, error, mask (True = bad).
    add_regs: list of [ntime] additional regressors already in CASCADe's normalised form.
    Returns dict(depth[nwave] (normalised transit depth, fraction), alpha[nwave], fitted, corrected)."""
    nw, nt = F.shape
    lcm = cascade_lc_models(t, U, orb, rp_model)
    # regressor data: masked points replaced by the channel's running median (CASCADe regresses on its cleaned set)
    Freg = F.copy()
    for i in range(nw):
        if M[i].any():
            med = pd.Series(np.where(M[i], np.nan, F[i])).rolling(15, center=True, min_periods=1).median()
            Freg[i, M[i]] = med.to_numpy()[M[i]]
    Efit = np.where(M, 1e8 * np.nanmedian(E), E)
    grid = CAS["return_lambda_grid"](*lam)
    alphas = np.zeros(nw) if alpha is None else np.array(alpha, float)
    fitted = np.zeros(nw)
    W = np.zeros((nw, nw))
    models = np.zeros((nw, nt))
    n_add = len(add_regs) + 2
    for i in range(nw):
        idx = np.flatnonzero(np.abs(np.arange(nw) - i) >= deltapix)
        X = np.vstack(list(add_regs) + [Freg[idx]])
        Xs, mean, scale = standard_scale(X)
        A = np.vstack([np.ones(nt), lcm[i], Xs]).T
        # 1.2.12 and later leave only intercept and transit unpenalised; 1.2.11 and earlier also the additional
        # regressors (compute_model: n_not_regularized = n_additional; diff of the 1.2.11 sdist against 46f9845)
        delta = CAS["create_regularization_matrix"]("value", A.shape[1], n_add if unreg_additional else 2)
        cov = np.diag(Efit[i] ** 2)
        a_in = grid if alpha is None else alphas[i]
        beta, rss, mse, dof, model, a_opt, aic = CAS["ridge"](A, F[i], cov, delta, a_in, criterium, 0.5)
        beta = beta.copy()
        beta[0] -= np.sum(beta[2:] * mean / scale)
        beta[2:] = beta[2:] / scale
        alphas[i] = a_opt
        fitted[i] = beta[1]
        W[i, idx] = beta[n_add:]
        models[i] = model
    # depth correction (cpm_model.py calculate_correction_matrix and processWorker.depth_correction)
    corr = np.identity(nw)
    for i in range(nw):
        for j in range(i + 1, nw):
            coeff, _, _ = CAS["ols"](lcm[i, :, None], lcm[j, :])
            corr[i, j] = coeff[0]
            corr[j, i] = 1 / coeff[0]
    K = np.identity(nw) - W * corr
    dmat = CAS["create_regularization_matrix"]("derivative", nw, 0)
    if regularize_dc:
        res = CAS["ridge"](K, fitted, np.diag(np.ones(nw)), dmat, CAS["return_lambda_grid"](*lamd))
        corrected, dc_alpha = res[0], res[-2]
    else:
        corrected, dc_alpha = CAS["ols"](K, fitted)[0], np.nan
    # normalisation against the fitted baseline (processWorker.process_lightcurve_fit)
    depth = np.zeros(nw)
    for i in range(nw):
        base = models[i] - corrected[i] * lcm[i]
        dn = F[i] / base
        cn = np.diag(Efit[i] ** 2) * np.diag(base**-2)
        nd, end, _ = CAS["ols"](lcm[i][:, None], dn - 1.0, covariance=cn)
        depth[i] = nd[0]  # CASCADe's lc model is negative in transit, so nd is the depth
    return dict(depth=depth, alpha=alphas, fitted=fitted, corrected=corrected, W=W, dc_alpha=dc_alpha)


# ---------------------------------------------------------------- scoring
def weighted_slope(wave, diff, sigma):
    """compare.group_bar's line: polyfit of diff against centred wave with w = 1/sigma; slope in ppm/um."""
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1.0 / sigma, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(wave) - 2)
    return float(coef[0] * 1e6), float(np.sqrt(cov[0, 0] * chi2) * 1e6)
