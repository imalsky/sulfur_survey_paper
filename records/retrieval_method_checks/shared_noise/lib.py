"""Transit-depth refit of saved Stage 4 light curves with the production model, and its joint block bootstrap.

Production model per bin: batman transit (orbit and limb darkening fixed) times (c0 + c1 t + r0 exp(-r1 dt)), flat
priors on c0, c1 and r0 and r1 uniform on [5, 100] per day. At a fixed r1 the depth is linear, so the posterior mean
of the depth is a weighted sum over an r1 grid. Light curves are averaged over ``NAVG`` integrations first.
"""

import ast
import glob
import re
from types import SimpleNamespace

import batman
import h5py
import numpy as np
import pandas as pd

DATA = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
SURVEY = "/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/hd189b"
VISITS = {"F322W2": "HD189733b_F322W2", "F444W": "HD189733b_F444W"}
NAVG = 15  # integrations per averaged point: 31 s (F322W2) and 41 s (F444W), far below the 20 min ingress
R1_GRID = np.linspace(5.0, 100.0, 20)  # per day: the prior range of the ramp rate
DEPTH_STEP = 1e-5  # finite-difference step in depth for the transit's derivative
PPM = 1e6


def settings(visit):
    """Return the fixed Stage 5 parameters and the clipped integration ranges."""
    chunk = f"{DATA}/{visit}/ecf/nrcalong/s5_sci/chunk00"
    epf = {}
    for line in open(glob.glob(chunk + "/*.epf")[0]):
        s = line.split("#")[0].split()
        if len(s) >= 2:
            epf[s[0]] = s[1]
    ecf = open(glob.glob(chunk + "/*.ecf")[0]).read()
    m = re.search(r"(?m)^manual_clip\s+(\[.*?\]\])", ecf)
    return epf, ast.literal_eval(m.group(1)) if m else []


def survey_table(group, lo, hi):
    """Return the row of the survey's data file for each bin, or -1 for a bin the survey leaves out."""
    tab = pd.read_csv(f"{SURVEY}/{group}_NRCALONG_R100.csv")
    row = np.full(len(lo), -1)
    for i in range(len(lo)):
        d = np.abs(tab.wave_low.values - lo[i]) + np.abs(tab.wave_hig.values - hi[i])
        if d.min() < 1e-5:
            row[i] = d.argmin()
    if (row >= 0).sum() != len(tab):
        raise RuntimeError(f"{group}: {(row >= 0).sum()} of {len(tab)} survey bins found in the Stage 4 file")
    return tab, row


def load(group, flux=None, lo=None, hi=None, ld=None, navg=NAVG):
    """Return one detector's averaged light curves and the pieces of the linear fits.

    ``flux`` [n_bin, n_int] with ``lo``, ``hi`` and ``ld`` replaces the Stage 4 light curves (another wavelength grid).
    """
    visit = VISITS[group]
    epf, clips = settings(visit)
    with h5py.File(glob.glob(f"{DATA}/{visit}/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0]) as h:
        t = h["time"][:] - float(epf["time_offset"])
        if flux is None:
            flux = np.where(h["mask"][:].astype(bool), np.nan, h["data"][:])
            lo, hi, ld = h["wave_low"][:], h["wave_hi"][:], h["exotic-ld_quad"][:]
    keep = np.ones(len(t), bool)
    for a, b in clips:
        keep[a:b] = False
    keep = np.flatnonzero(keep)
    # averaged points inside runs of consecutive integrations
    runs = np.split(keep, np.flatnonzero(np.diff(keep) > 1) + 1)
    pts, seg = [], []
    for k, r in enumerate(runs):
        n = len(r) // navg
        pts.append(r[: n * navg].reshape(n, navg))
        seg += [k] * n
    pts = np.concatenate(pts)
    flux = flux / np.nanmedian(flux[:, keep], axis=1)[:, None]
    F = np.nanmean(flux[:, pts], axis=2)
    if not np.isfinite(F).all():
        raise RuntimeError("an averaged point has no valid integration")
    d = SimpleNamespace(group=group, epf=epf, lo=lo, hi=hi, wl=0.5 * (lo + hi), F=F, seg=np.array(seg), ld=ld)
    d.t_int = t[pts]
    d.t = d.t_int.mean(axis=1)
    d.t0_start = t[keep[0]]  # Eureka's ramp clock starts at the first kept integration
    d.cad_min = navg * np.median(np.diff(t)) * 1440
    # per-integration scatter of each bin from first differences: the noise the quoted errors rest on
    sd1 = np.nanstd(np.diff(flux[:, keep], axis=1), axis=1) / np.sqrt(2)
    d.sd_white = sd1 / np.sqrt(navg)
    return d


def transit(d, i, depth):
    """Return the averaged transit model of bin i."""
    p = batman.TransitParams()
    e = d.epf
    p.t0, p.per, p.a, p.inc = (float(e[k]) for k in ("t0", "per", "a", "inc"))
    p.ecc, p.w, p.limb_dark, p.u = 0.0, 90.0, "quadratic", list(d.ld[i])
    p.rp = np.sqrt(depth)
    return batman.TransitModel(p, d.t_int.ravel()).light_curve(p).reshape(d.t_int.shape).mean(axis=1)


def linear_fits(d, depth0):
    """Build each bin's linear fit at every r1: depth rows ``P`` [bin, r1, t], bases ``Q`` and weights.

    ``depth0`` [n_bin] is the depth the transit is linearised at. The baseline columns multiply the transit.
    """
    nb, nt, nr = len(depth0), len(d.t), len(R1_GRID)
    d.f0 = np.empty((nb, nt))
    d.P = np.empty((nb, nr, nt))
    d.Q = np.empty((nb, nr, 4, nt))
    d.var_unit = np.empty((nb, nr))
    d.logdet = np.empty((nb, nr))
    dt = d.t - d.t0_start
    for i in range(nb):
        f0 = transit(d, i, depth0[i])
        g = (transit(d, i, depth0[i] + DEPTH_STEP) - f0) / DEPTH_STEP
        d.f0[i] = f0
        for k, r1 in enumerate(R1_GRID):
            X = np.stack([g, f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-r1 * dt)], axis=1)
            q, r = np.linalg.qr(X)
            ri = np.linalg.inv(r)
            d.Q[i, k] = q.T
            d.P[i, k] = ri[0] @ q.T
            d.var_unit[i, k] = ri[0] @ ri[0]
            d.logdet[i, k] = -np.log(np.abs(np.diag(r))).sum()
    d.depth0 = np.asarray(depth0)
    return d


def fit(d, Y, sd):
    """Return the posterior mean and sd of the depth change from ``depth0`` for data ``Y`` [n_bin, n_t].

    ``Y`` is F - f0 c0 up to baseline terms (any multiple of the baseline columns is absorbed). ``sd`` [n_bin] is the
    white noise per averaged point. Third result: the residuals at the best r1.
    """
    dk = np.einsum("ikt,it->ik", d.P, Y)
    c = np.einsum("ikjt,it->ikj", d.Q, Y)
    fitted2 = (c**2).sum(axis=2)
    lw = 0.5 * fitted2 / sd[:, None] ** 2 + d.logdet
    w = np.exp(lw - lw.max(axis=1, keepdims=True))
    w /= w.sum(axis=1, keepdims=True)
    m = (w * dk).sum(axis=1)
    v = (w * (d.var_unit * sd[:, None] ** 2 + (dk - m[:, None]) ** 2)).sum(axis=1)
    b = lw.argmax(axis=1)
    i = np.arange(len(b))
    res = Y - np.einsum("ijt,ij->it", d.Q[i, b], c[i, b])
    return m, np.sqrt(v), res


def ramp_truth(d):
    """Split the data at the white-light ramp rate: the fitted curves and the residuals, each [n_bin, n_t]."""
    k = np.abs(R1_GRID - float(d.epf["r1"])).argmin()
    c = np.einsum("ijt,it->ij", d.Q[:, k], d.F)
    truth = np.einsum("ijt,ij->it", d.Q[:, k], c)
    return truth, d.F - truth


def block_index(d, block, rng):
    """Return one resample's point indices: blocks of ``block`` points that never cross a gap."""
    nt = len(d.t)
    starts = np.flatnonzero(d.seg[: nt - block + 1] == d.seg[block - 1 :])
    s = rng.choice(starts, size=nt // block + 2)
    return (s[:, None] + np.arange(block)).ravel()[rng.integers(block) :][:nt]


def fit_many(d, truth, res, idx, sd):
    """Return the refitted depth changes [n_boot, n_bin] of ``truth + res[:, idx]``, ``idx`` [n_boot, n_t].

    The arithmetic of ``fit`` for many data sets at once; ``check_refit.py`` holds the two equal.
    """
    nr = len(R1_GRID)
    out = np.empty((len(idx), len(truth)))
    for i in range(len(truth)):
        Y = truth[i][:, None] + res[i][idx].T
        dk = d.P[i] @ Y  # [r1, boot]
        c = d.Q[i].reshape(nr * 4, -1) @ Y
        lw = 0.5 * (c**2).reshape(nr, 4, -1).sum(axis=1) / sd[i] ** 2 + d.logdet[i][:, None]
        w = np.exp(lw - lw.max(axis=0))
        out[:, i] = (w * dk).sum(axis=0) / w.sum(axis=0)
    return out


def bootstrap(d, truth, res, sd, minutes, n_boot, rng):
    """Return refitted depth changes [n_boot, n_bin] with the same time blocks for every bin."""
    block = max(1, round(minutes / d.cad_min))
    idx = np.stack([block_index(d, block, rng) for _ in range(n_boot)])
    return fit_many(d, truth, res, idx, sd)


def corr(C):
    """Return the correlation matrix of a covariance."""
    s = np.sqrt(np.diag(C))
    return C / np.outer(s, s)


def regularised(C_block, C_fast, kind):
    """Return the block-bootstrap covariance made safe to invert.

    ``C_fast`` is the covariance at a block of one averaged point: shared and independent fast noise, measured on
    hundreds of points. ``raw``: ``C_block``. ``id<x>``: the correlation mixed with a fraction x of the identity.
    ``fast<x>``: the correlation mixed with a fraction x of ``C_fast``'s. ``mode<k>``: with A A' = ``C_fast``, the k
    largest eigenvectors of A^-1 C_block A^-T keep their eigenvalues and all others take the mean of the rest: slow
    noise in k wavelength patterns on top of the fast noise. The diagonal is ``C_block``'s in the first three.
    """
    s = np.sqrt(np.diag(C_block))
    if kind == "raw":
        return C_block
    if kind.startswith("id"):
        x = float(kind[2:])
        return ((1 - x) * corr(C_block) + x * np.eye(len(s))) * np.outer(s, s)
    if kind.startswith("fast"):
        x = float(kind[4:])
        return ((1 - x) * corr(C_block) + x * corr(C_fast)) * np.outer(s, s)
    k = int(kind[4:])
    A = np.linalg.cholesky(C_fast)
    e, V = np.linalg.eigh(np.linalg.solve(A, np.linalg.solve(A, C_block).T))
    e = np.r_[np.full(len(e) - k, e[: len(e) - k].mean()), e[len(e) - k :]]
    return A @ (V * e) @ V.T @ A.T


SHIFTS = (-1.4, -1.2, -1.0, -0.8, -0.6, -0.4, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6)  # fake dips, transit durations
MAX_WHITE_RATIO = 2.5  # a shift is used where its white error is under this many times the real transit's


def _dip(d, i, depth, shift):
    """Return the transit shape (model - 1) / depth centred ``shift`` days late; its amplitude is a depth."""
    e = SimpleNamespace(**vars(d))
    e.epf = dict(d.epf, t0=str(float(d.epf["t0"]) + shift))
    return (transit(e, i, depth) - 1.0) / depth


def fake_dips(d):
    """Return the depth filters [dip, bin, t] of one extra dip per usable shift, fitted beside the real transit.

    The ramp rate is the white-light one. ``filters @ F`` is the dip's depth in each bin, zero without noise.
    """
    nb = len(d.f0)
    fine = SimpleNamespace(**vars(d))
    fine.t_int = d.t_int.reshape(-1, 1)
    dur = np.ptp(d.t_int.ravel()[transit(fine, 0, d.depth0[0]) - 1.0 < -0.01 * d.depth0[0]])
    ramp = np.exp(-float(d.epf["r1"]) * (d.t - d.t0_start))
    out, used, base = [], [], None
    for k in (0.0, *SHIFTS):
        P = np.empty((nb, len(d.t)))
        for i in range(nb):
            f0 = d.f0[i]
            real = (transit(d, i, d.depth0[i] + DEPTH_STEP) - f0) / DEPTH_STEP
            cols = [f0, f0 * (d.t - d.t.mean()), f0 * ramp, real] + ([_dip(d, i, d.depth0[i], k * dur)] if k else [])
            P[i] = np.linalg.pinv(np.stack(cols, axis=1))[-1]
        err = np.median(np.sqrt((P**2).sum(axis=1)) * d.sd_white)
        if base is None:
            base = err
        elif err < MAX_WHITE_RATIO * base:
            out.append(P)
            used.append(k)
    return np.array(out), used


def slope_filter(wl, err):
    """Return the weights of the slope of a line fitted with errors ``err``."""
    A = np.stack([wl - wl.mean(), np.ones_like(wl)], axis=1)
    W = err**-2.0
    return np.linalg.solve(A.T @ (W[:, None] * A), A.T * W)[0]


def slope_excess(d, filters, F):
    """Return the rms over the fake dips of their slope over its white error: 1 for white, independent noise."""
    return np.sqrt(np.mean([(h @ np.einsum("it,it->i", P, F)) ** 2 / w for P, h, w in _dip_slopes(d, filters)]))


def _dip_slopes(d, filters):
    """Yield each fake dip's filter, its slope weights and the slope's white variance."""
    for P in filters:
        err = np.sqrt((P**2).sum(axis=1)) * d.sd_white
        h = slope_filter(d.wl, err)
        yield P, h, h**2 @ err**2


def slow_kernel(d, minutes):
    """Return the correlation [t, t] of an Ornstein-Uhlenbeck series; the kept points count as consecutive."""
    lag = np.abs(np.arange(len(d.t))[:, None] - np.arange(len(d.t))[None, :])
    return np.exp(-lag * d.cad_min / minutes)


class SlowSlope:
    """The slow noise that is linear in wavelength: its size from the fake dips, its variance on the real depths.

    ``minutes`` is its correlation time. The size solves: mean over the dips of (slope^2 / white variance) = fast
    part + size^2 times the response of each dip's own filter.
    """

    def __init__(self, d, truth, err, minutes, rng, n_mc=400):
        self.d, self.filters = d, fake_dips(d)[0]
        K = slow_kernel(d, minutes)
        self.pp = [(P @ P.T) for P in self.filters]
        self.gain = np.mean([np.einsum("it,it->i", P @ K, P).mean() / w for P, _, w in _dip_slopes(d, self.filters)])
        # the real depths' response goes through the full fit, which marginalises the ramp rate
        L, unit = np.linalg.cholesky(K), 1e-4  # per um: a typical size, for the fit's mild nonlinearity
        line = d.wl - d.wl.mean()
        h = slope_filter(d.wl, err)
        base = h @ fit(d, truth, d.sd_white)[0]
        s = [h @ fit(d, truth + unit * np.outer(line, L @ rng.standard_normal(len(d.t))), d.sd_white)[0] - base for _ in range(n_mc)]
        self.response = np.mean(np.square(s)) / unit**2

    def size2(self, F, S):
        """Return the squared size (per um)^2 for light curves ``F`` whose averaged points have covariance ``S``."""
        v = [((h @ np.einsum("it,it->i", P, F)) ** 2 / w, h @ (S * pp) @ h / w) for (P, h, w), pp in zip(_dip_slopes(self.d, self.filters), self.pp)]
        seen, fast = np.mean(v, axis=0)
        return max(0.0, (seen - fast) / self.gain)

    def widen(self, C, C_fast, err, size2):
        """Return ``C`` with its slope variance raised to fast noise plus slow slope noise; nothing is taken away."""
        h = slope_filter(self.d.wl, err)
        line = self.d.wl - self.d.wl.mean()
        missing = max(0.0, h @ C_fast @ h + size2 * self.response - h @ C @ h)
        return C + missing * np.outer(line, line)
