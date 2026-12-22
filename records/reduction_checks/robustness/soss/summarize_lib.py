"""Metrics and CSVs from alt_<target>.pkl and mask_<target>.pkl.
usage: summarize.py -> csv/<target>.csv (per-bin change per alternative), metrics.csv (one row per visit, order, alternative),
junction.csv (order 2 against order 1 at their junction)

Per alternative, against the least-squares refit of production (same code, production choices), weights w = 1/e_prod^2
(e_prod: the shipped per-bin depth error). Two selections of bins: 'all' (the whole order) and 'win' (the bins the retrieval
fits: order 1 only, >= 1.02 um, present in the survey copy of the spectrum; empty for order 2).
  offset   weighted mean change (ppm); not judged (the retrieval's per-group offsets absorb it)
  slope    weighted straight-line slope of the change (ppm/um); sig_slope = 1/sqrt(sum w (lam - mean)^2)
  S        peak-to-peak over the selection of the offset-removed weighted quadratic fit of the change, in units of the
           selection's median per-bin error: the slope-plus-curvature size
  F        largest |mean change inside a feature window - mean change outside| (offset removed) in median per-bin errors;
           windows blue < 1.0 um (whole order only), 1.30-1.50 um, 1.75-2.00 um
  p_S, p_F fraction of 400 random permutations of the per-bin normalised change (change - offset)/e_prod over the bins with
           S (F) at least as large: the chance level of a noise-like change; the null for alternatives that add a free
           parameter (a refit then changes every bin by noise)
  E        median over bins of err_alt/err_base - 1
  dchi2    median over channels of the base-scaled chi-square gain of the alternative (positive: alternative fits better),
           for alternatives fitted to the same integrations; the fit-quality annotation of orbit rows
"""
import glob
import os
import pickle

import numpy as np
import pandas as pd

import rb

PPM = 1e6
FEATURES = {"blue<1.0": (0.0, 1.0), "water1.30-1.50": (1.30, 1.50), "water1.75-2.00": (1.75, 2.00)}
SURVEY = {"HAT-P-12b": "hatp12b", "WASP-39b": "w39b", "WASP-166b": "w166b", "WASP-96b": "w96b", "TOI-1130b": "toi1130b",
          "WASP-107b": "w107b"}
FREEDOM = ("base_quad", "ld_prior0.1", "ld_prior0.2", "ld_free", "event_step")
NPERM = 400
RNG = np.random.default_rng(20261221)


def window_mask(tgt, order, wave):
    if order != "order1":
        return np.zeros(wave.size, bool)
    sv = pd.read_csv(
        f"/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/{SURVEY[tgt.replace('_SOSS', '')]}/SOSS_ORDER1_R100.csv",
        index_col=0)
    return np.isin(np.round(wave, 5), np.round(sv["wave"].to_numpy(), 5))


def sf(x, d, e):
    """S and F (and slope terms) of the change d (ppm) at x (um) with errors e (ppm), offset removed."""
    w = 1 / e**2
    ebar = float(np.median(e))
    off = np.sum(w * d) / np.sum(w)
    xm = np.sum(w * x) / np.sum(w)
    sxx = np.sum(w * (x - xm) ** 2)
    half = 0.5 * (x.max() - x.min())
    xx = (x - 0.5 * (x.max() + x.min())) / half
    A = np.vstack([np.ones_like(xx), xx, xx**2]).T
    c = np.linalg.lstsq(A * np.sqrt(w)[:, None], d * np.sqrt(w), rcond=None)[0]
    g = np.linspace(-1, 1, 41)
    S = float(np.ptp(c[1] * g + c[2] * g**2) / ebar)
    dd = d - off
    F, Fname = 0.0, ""
    for nm, (a, b) in FEATURES.items():
        inn = (x >= a) & (x < b)
        if inn.sum() < 2 or (~inn).sum() < 2:
            continue
        f = abs(np.sum(w[inn] * dd[inn]) / np.sum(w[inn]) - np.sum(w[~inn] * dd[~inn]) / np.sum(w[~inn])) / ebar
        if f > F:
            F, Fname = float(f), nm
    slope = float(np.sum(w * (x - xm) * (d - off)) / sxx)
    return dict(offset=float(off), slope=slope, sig_slope=float(1 / np.sqrt(sxx)), S=S, F=F, F_window=Fname,
                resid_rms=float(np.sqrt(np.mean(((d - A @ c) / e) ** 2))), ebar=ebar)


def metrics(x, d, e, null=False):
    out = sf(x, d, e)
    out["tilt"] = float(abs(out["slope"]) * (x.max() - x.min()) / out["ebar"])
    if null:
        z = (d - out["offset"]) / e
        S = np.empty(NPERM)
        F = np.empty(NPERM)
        for k in range(NPERM):
            r = sf(x, RNG.permutation(z) * e, e)
            S[k], F[k] = r["S"], r["F"]
        out["p_S"] = float(np.mean(S >= out["S"]))
        out["p_F"] = float(np.mean(F >= out["F"]))
        out["S95"], out["F95"] = float(np.quantile(S, 0.95)), float(np.quantile(F, 0.95))
    return out


