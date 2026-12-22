"""Preview: reweight the finished HD 189733b posterior (published 83 + 56 bins) from the diagonal to the full matrix.

The run's bins are not the survey's, so the correlation is measured on the run's own bins from our Stage 4 channel
spectra. The model spectra are the 200 weighted posterior rows re-solved cold for the UV test (moses*.npz); both
likelihoods are taken at the same saved spectrum, so the UV file cancels to first order.
"""

import glob

import h5py
import numpy as np
from scipy.special import log_ndtr

import lib

ROOT = "/home/imalsky/VULCAN_Project"
RUN = f"{ROOT}/vulcan-retrieval/output/survey_reports/hd189733b_all_nautilus"
ROWS = f"{ROOT}/sulfur_survey_paper/records/retrieval_method_checks/model/uv_sensitivity/out"
LAM, MINUTES, N_BOOT = 0.05, 15, 20000
MIN_CHANNELS = 5  # a bin with fewer of our channels takes the correlation of its nearest measured bins


def channel_curves(group, lo, hi):
    """Return light curves [n_bin, n_int] summed over the unmasked channels of each bin."""
    f = glob.glob(f"{lib.DATA}/{lib.VISITS[group]}/nrcalong/Stage4_sci/*/ap*/*SpecData.h5")[0]
    with h5py.File(f) as h:
        wave, spec, bad = h["wave_1d"][:], h["optspec"][:], h["optmask"][:].astype(bool)
    spec = np.where(bad, np.nan, spec)
    good = np.isfinite(spec).mean(axis=0) > 0.99
    med = np.nanmedian(spec, axis=0)
    out = []
    for a, b in zip(lo, hi):
        c = np.flatnonzero((wave >= a) & (wave < b) & good)
        if len(c) < MIN_CHANNELS:
            out.append(np.full(len(spec), np.nan))
            continue
        # a missing sample takes its channel's median, scaled by the integration's other channels
        s = np.where(np.isnan(spec[:, c]), med[c] * (np.nansum(spec[:, c], axis=1) / np.where(np.isnan(spec[:, c]), 0, med[c]).sum(axis=1))[:, None], spec[:, c])
        out.append(s.sum(axis=1))
    return np.array(out), wave[good]


def correlation(group, lo, hi, depth, minutes, seed=1):
    """Return the bootstrap correlation and errors on any bins of a detector."""
    base = lib.load(group)
    flux, wave = channel_curves(group, lo, hi)
    have = np.flatnonzero(np.isfinite(flux).all(axis=1))
    n_all, mid_all = len(lo), 0.5 * (lo + hi)
    flux, lo, hi, depth = flux[have], lo[have], hi[have], depth[have]
    mid = 0.5 * (lo + hi)
    ld = np.stack([np.interp(mid, base.wl, base.ld[:, k]) for k in range(2)], axis=1)
    x = flux / np.median(flux, axis=1)[:, None]
    flux = np.where(np.abs(x - np.median(x, axis=0)) > 0.02, np.nan, flux)  # cosmic-ray outliers, over 5 sd
    d = lib.load(group, flux, lo, hi, ld)
    lib.linear_fits(d, depth)
    truth, res = lib.ramp_truth(d)
    _, s, _ = lib.fit(d, d.F, d.sd_white)
    B = lib.bootstrap(d, truth, res, d.sd_white, minutes, N_BOOT, np.random.default_rng(seed))
    c, e = np.corrcoef(B.T), B.std(axis=0)
    if len(have) == n_all:
        return c, e, s
    print(f"  {group}: no {MIN_CHANNELS} channels of ours in {n_all - len(have)} bins, at", np.round(np.delete(mid_all, have), 3))
    near = np.abs(mid_all[:, None] - mid[None, :]).argmin(axis=1)
    off = c - np.eye(len(c))
    load = off.sum(axis=1) / np.sqrt(off.sum() * (1 - 1 / len(c)))  # one common factor
    full = np.outer(load[near], load[near])
    full[np.ix_(have, have)] = c
    np.fill_diagonal(full, 1.0)
    return full, e[near], s[near]


def log_marginal(r, s, rho, group, groups, prior=(-600e-6, 600e-6)):
    """Return the log likelihood of residual rows ``r`` with a flat offset on every group but the first."""
    out = np.zeros(len(r))
    for k, g in enumerate(groups):
        i = group == g
        C = rho[np.ix_(i, i)] * np.outer(s[i], s[i])
        u = np.linalg.solve(C, np.ones(i.sum()))
        W, R = u.sum(), r[:, i] @ u
        S = np.einsum("ni,ni->n", r[:, i], np.linalg.solve(C, r[:, i].T).T)
        out += -0.5 * S - 0.5 * np.linalg.slogdet(C)[1] - 0.5 * i.sum() * np.log(2 * np.pi)
        if k:
            sd, o = W**-0.5, R / W
            a, c = (prior[1] - o) / sd, (prior[0] - o) / sd
            out += 0.5 * R**2 / W + 0.5 * np.log(2 * np.pi) + np.log(sd) + np.log(np.exp(log_ndtr(a)) - np.exp(log_ndtr(c))) - np.log(prior[1] - prior[0])
    return out


def main():
    obs = np.load(f"{RUN}/observations.npz")
    group, groups = obs["group"].astype(str), ["F322W2", "F444W"]
    # the summation against the Stage 4 light curves on the survey's F444W bins
    b = lib.load("F444W")
    tab, row = lib.survey_table("F444W", b.lo, b.hi)
    lib.linear_fits(b, tab["rp/rs"].values[row] ** 2)
    t, res = lib.ramp_truth(b)
    B = lib.bootstrap(b, t, res, b.sd_white, MINUTES, N_BOOT, np.random.default_rng(1))
    r2, e2, _ = correlation("F444W", b.lo, b.hi, tab["rp/rs"].values[row] ** 2, MINUTES)
    print("check on the survey's F444W bins, summed here - Stage 4: correlation mean %.3f max %.3f; error ratio %.3f" % ((r2 - np.corrcoef(B.T)).mean(), abs(r2 - np.corrcoef(B.T)).max(), np.median(e2 / B.std(axis=0))))

    parts = [np.load(f) for f in sorted(glob.glob(f"{ROWS}/moses_*.npz")) + sorted(glob.glob(f"{ROWS}/moses200_*.npz"))]
    ok = np.concatenate([p["ok"] for p in parts]).astype(bool)
    row = np.concatenate([p["post_row"] for p in parts])[ok]
    mu = np.concatenate([p["mu"] for p in parts])[ok]
    logl = np.concatenate([p["logL"] for p in parts])[ok]
    r = obs["depth"] - mu
    diag = log_marginal(r, obs["sigma"], np.eye(len(group)), group, groups)
    print("rows", ok.sum(), "| diagonal log L here - saved: max", abs(diag - logl).max())

    post = np.load(f"{RUN}/nautilus_posterior.npz")
    names = [str(n) for n in post["param_names"]]
    th = post["theta"][row]
    q = {n: th[:, names.index(n)] for n in names}
    show = {"ln C/O": q["c_o"], "ln O/H": q["lnZ"], "ln S/H": q["lnZ"] + q["s_o"], "ln S/O": q["s_o"], "lnKzz": q["lnKzz"], "Tirr": q["Tirr"]}
    for minutes in (5, MINUTES, 30):
        rho = np.zeros((len(group), len(group)))
        ratio = np.empty(len(group))
        for g in groups:
            i = np.flatnonzero(group == g)
            c, sb, s = correlation(g, obs["wl_lo"][i], obs["wl_hi"][i], obs["depth"][i], minutes)
            rho[np.ix_(i, i)] = (1 - LAM) * c + LAM * np.eye(len(i))
            ratio[i] = sb / obs["sigma"][i]
            iu = np.triu_indices(len(i), 1)
            print(f"{minutes} min {g}: r mean {c[iu].mean():.3f} neighbour {np.diag(c, 1).mean():.3f}; our error / published {np.median(s / obs['sigma'][i]):.2f}")
        for lab, sig in (("correlation only", obs["sigma"]), ("bootstrap variances", obs["sigma"] * ratio)):
            full = log_marginal(r, sig, rho, group, groups)
            d = full - diag
            w = np.exp(d - d.max())
            w /= w.sum()
            print(f"  {lab}: ESS {1 / (w**2).sum():.1f} of {len(w)}, largest weight {w.max():.2f}, sd of dlogL {d.std():.2f}")
            for n, x in show.items():
                m0, s0, m1 = x.mean(), x.std(), w @ x
                print(f"    {n:7s} shift {(m1 - m0) / s0:+.2f} sd, width x{np.sqrt(w @ (x - m1) ** 2) / s0:.2f}")


if __name__ == "__main__":
    main()
