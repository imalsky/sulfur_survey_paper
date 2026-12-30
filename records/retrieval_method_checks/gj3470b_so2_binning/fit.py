"""Does SO2 on GJ 3470b hold when the bins widen? The published NIRCam spectrum, fitted with and without SO2 at two bin widths.

    python fit.py WIDTH NPROC [SO2]     WIDTH: 1 (the published 0.015 um bins) or 2 (0.03 um). With SO2 given, the fit leaves it out.
    python fit.py check                 one likelihood per case, no fit

The model, priors and sampler are those of records/retrieval_method_checks/second_retrieval (petitRADTRANS, free abundances).
Fixed before the fits: SO2 holds if the fit with SO2 is preferred at 3 sigma or more (Sellke et al. 2001) at both widths.
"""
import re
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from nautilus import Prior, Sampler
from scipy.special import log_ndtr
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "records/retrieval_method_checks/second_retrieval"))
from fwd import GASES as ALL, Model  # noqa: E402

RAW = PAPER / "records/published_spectra/raw/beatty24_GJ3470b"
FILES = {"F322W2": "apjlad55e9t3_mrt.txt", "F444W": "apjlad55e9t4_mrt.txt"}
# runs/survey/gj3470b_all.yaml
RP, RSTAR, GRAV, SIG_M, LNR0 = 2.935002e9, 3.805479e10, 652.44, 0.0922, (-0.2231435513142097, 0.1823215567939546)
OFF, G_NEWTON = 600e-6, 6.6743e-8
M0 = GRAV * RP**2 / G_NEWTON


def spectrum(width):
    """Published bins, joined `width` at a time (weighted means); a leftover bin at the red end of a filter is dropped."""
    out = []
    for name, f in FILES.items():
        t = np.array([ln.split()[:4] for ln in (RAW / f).read_text().splitlines() if re.match(r"^\d\.\d+\s+\d\.\d+\s+\d+", ln)], float)
        n = len(t) // width
        t = t[: n * width].reshape(n, width, 4)
        if not np.allclose(t[:, 1:, 0], t[:, :-1, 1]):
            raise ValueError(f"{name}: joined bins do not touch")
        w = t[:, :, 3] ** -2.0
        out += [(a, b, d * 1e-6, s * 1e-6, name) for a, b, d, s in zip(t[:, 0, 0], t[:, -1, 1], (w * t[:, :, 2]).sum(1) / w.sum(1), w.sum(1) ** -0.5, strict=True)]
    lo, hi, y, s, g = zip(*out, strict=True)
    return *(np.array(v) for v in (lo, hi, y, s)), np.array(g)


def setup(width, gas):
    global lo, hi, y, s, g, model, GAS, prior
    GAS = gas
    lo, hi, y, s, g = spectrum(width)
    model = Model(lo, hi)
    prior = Prior()
    prior.add_parameter("T", dist=(300.0, 2000.0))
    for k in ALL:
        if k != gas:
            prior.add_parameter(k, dist=(-12.0, -0.5))
    prior.add_parameter("lnR0", dist=LNR0)
    prior.add_parameter("m", dist=norm(1.0, SIG_M))
    prior.add_parameter("log_kappa", dist=(-7.0, 1.0))
    prior.add_parameter("alpha", dist=(0.0, 12.0))


def log_l(p):
    vmr = {k: 10 ** p[k] if k != GAS else 1e-30 for k in ALL}
    if sum(vmr.values()) > 0.9 or p["m"] <= 0.05:
        return -1e30
    try:
        mu = model.depth(p["T"], vmr, p["log_kappa"], p["alpha"], RP * np.exp(p["lnR0"]), M0 * p["m"], RSTAR)
    except Exception:  # a model pRT refuses (an atmosphere not bound at 1e-8 bar)
        return -1e30
    if not np.isfinite(mu).all():
        return -1e30
    out = -0.5 * np.log(2 * np.pi * s**2).sum()
    for k in FILES:
        q = g == k
        r, w = y[q] - mu[q], 1 / s[q] ** 2
        out -= 0.5 * (w @ r**2)
        if k != "F322W2":  # a free shift, uniform on +-600 ppm, integrated out
            big, a = w.sum(), w @ r / w.sum()
            z = np.sqrt(big)
            up, dn = log_ndtr(z * (OFF - a)), log_ndtr(z * (-OFF - a))
            out += 0.5 * big * a**2 + 0.5 * np.log(2 * np.pi / big) - np.log(2 * OFF) + up + np.log1p(-np.exp(min(dn - up, -1e-15)))
    return float(out) if np.isfinite(out) else -1e30


if __name__ == "__main__":
    if sys.argv[1] == "check":
        for width in (1, 2):
            setup(width, None)
            p = {k: -6.0 for k in ALL} | {"H2O": -1.1, "CO2": -2.5, "CH4": -4.05, "T": 500.0, "lnR0": 0.0, "m": 1.0, "log_kappa": -5.0, "alpha": 1.0}
            for so2 in (-10.0, -3.57):
                t0 = time.time()
                best = max((log_l(p | {"SO2": so2, "lnR0": r}), r) for r in np.linspace(-0.08, 0.04, 25))
                print(width, len(y), dict(zip(*np.unique(g, return_counts=True), strict=True)), "um", lo[0], hi[-1], "median error ppm", round(np.median(s) * 1e6, 1), "SO2", so2, "best ln L", best, f"{(time.time() - t0) / 25:.2f} s a spectrum")
        sys.exit()
    width, nproc, gas = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else None
    if gas not in (None, "SO2"):
        raise ValueError(f"{gas}: only SO2 is left out")
    setup(width, gas)
    tag = f"width{width}" + ("_no_SO2" if gas else "")
    t0 = time.time()
    with get_context("fork").Pool(nproc) as pool:
        sm = Sampler(prior, log_l, n_live=1000, pool=(pool, None), n_batch=96, seed=1, filepath=str(HERE / f"{tag}.hdf5"), resume=True)
        sm.run(n_eff=3000, verbose=False, discard_exploration=False)
    x, lw, ll = sm.posterior()
    np.savez(HERE / f"{tag}_fit.npz", x=x, log_w=lw, log_l=ll, names=np.array(prior.keys), log_z=sm.log_z, n_like=sm.n_like, bins=len(y))
    w = np.exp(lw - lw.max())
    w /= w.sum()
    print(tag, f"{(time.time() - t0) / 60:.0f} min on {nproc} cores, {sm.n_like} spectra, ln Z {sm.log_z:.2f}, best ln L {ll.max():.1f} for {len(y)} bins")
    for j, k in enumerate(prior.keys):
        i = np.argsort(x[:, j])
        print(f"{k:10s}", np.round(np.interp([0.16, 0.5, 0.84], np.cumsum(w[i]), x[i, j]), 2))
