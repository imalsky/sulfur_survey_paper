"""The simple second fit of one planet: free constant abundances, one temperature, one power-law cloud (petitRADTRANS + nautilus).

    python fit.py CASE RUN_FOLDER NPROC [GAS]      writes CASE_fit.npz (CASE_no_GAS_fit.npz without that gas); bins, errors and
                                                  groups are the main run's
"""
import json
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from fwd import GASES as ALL, Model
from nautilus import Prior, Sampler
from scipy.special import log_ndtr
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
case, folder, nproc = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3])
gas = sys.argv[4] if len(sys.argv) > 4 else None
if gas and gas not in ALL:
    raise ValueError(f"{gas} is not one of {ALL}")
GASES = [g for g in ALL if g != gas]
tag = f"{case}_no_{gas}" if gas else case
d = json.loads((folder / "config.nas.json").read_text())
o = np.load(folder / "observations.npz")
used = np.isfinite(o["sigma"])
lo, hi, y, s, g = (o[k][used] for k in ("wl_lo", "wl_hi", "depth", "sigma", "group"))
g = g.astype(str)
OFF, G_NEWTON = 600e-6, 6.6743e-8
M0 = d["tp_gravity_cgs"] * d["rp_cm"] ** 2 / G_NEWTON
model = Model(lo, hi)

prior = Prior()
prior.add_parameter("T", dist=(300.0, 2000.0))
for k in GASES:
    prior.add_parameter(k, dist=(-12.0, -0.5))
prior.add_parameter("lnR0", dist=tuple(d["prior_lnR0"]))
prior.add_parameter("m", dist=norm(1.0, d["prior_lnM_sigma"]))
prior.add_parameter("log_kappa", dist=(-7.0, 1.0))
prior.add_parameter("alpha", dist=(0.0, 12.0))


def log_l(p):
    vmr = {k: 10 ** p[k] if k != gas else 1e-30 for k in ALL}
    if sum(vmr.values()) > 0.9 or p["m"] <= 0.05:
        return -1e30
    try:
        mu = model.depth(p["T"], vmr, p["log_kappa"], p["alpha"], d["rp_cm"] * np.exp(p["lnR0"]), M0 * p["m"], d["rstar_cm"])
    except Exception:  # a model pRT refuses (an atmosphere not bound at 1e-8 bar)
        return -1e30
    if not np.isfinite(mu).all():
        return -1e30
    out = -0.5 * np.log(2 * np.pi * s**2).sum()
    for k in dict.fromkeys(g):
        q = g == k
        r, w = y[q] - mu[q], 1 / s[q] ** 2
        out -= 0.5 * (w @ r**2)
        if k != d["offset_reference"]:  # a free shift, uniform on +-600 ppm, integrated out
            big, a = w.sum(), w @ r / w.sum()
            z = np.sqrt(big)
            up, dn = log_ndtr(z * (OFF - a)), log_ndtr(z * (-OFF - a))
            out += 0.5 * big * a**2 + 0.5 * np.log(2 * np.pi / big) - np.log(2 * OFF) + up + np.log1p(-np.exp(min(dn - up, -1e-15)))
    return float(out) if np.isfinite(out) else -1e30


if __name__ == "__main__":
    t0 = time.time()
    with get_context("fork").Pool(nproc) as pool:
        sm = Sampler(prior, log_l, n_live=1000, pool=(pool, None), seed=1, filepath=str(HERE / f"{tag}.hdf5"), resume=False)
        sm.run(n_eff=3000, verbose=False, discard_exploration=False)
    x, lw, ll = sm.posterior()
    np.savez(HERE / f"{tag}_fit.npz", x=x, log_w=lw, log_l=ll, names=np.array(prior.keys), log_z=sm.log_z, n_like=sm.n_like, bins=len(y))
    w = np.exp(lw - lw.max())
    w /= w.sum()
    print(tag, f"{(time.time() - t0) / 60:.0f} min on {nproc} cores, {sm.n_like} spectra, ln Z {sm.log_z:.1f}, best chi2 {-2 * (ll.max() + 0.5 * np.log(2 * np.pi * s**2).sum()):.0f} (with the integrated offsets' term) for {len(y)} bins")
    for j, k in enumerate(prior.keys):
        i = np.argsort(x[:, j])
        print(f"{k:10s}", np.round(np.interp([0.16, 0.5, 0.84], np.cumsum(w[i]), x[i, j]), 2))
