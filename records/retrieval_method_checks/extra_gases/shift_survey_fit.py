"""How far do WASP-107b's CS2 and the height of its cloud pull the survey fit, which can make neither?

usage: python shift_survey_fit.py CK_FOLDER OBS_FOLDER ROWS_FOLDER POSTERIOR NEW_ERRORS   (petitRADTRANS environment)
Run from this folder. CK_FOLDER is the input of band_shapes.py. OBS_FOLDER holds the observed bins with their covariance
(wasp107b.obs.npz, wasp107b.config.json), ROWS_FOLDER a sample of the survey fit's rows (wasp107b_rows.npz) with their
spectra (wasp107b_mu_*of3.npz), POSTERIOR is the fit's nautilus_posterior.npz, NEW_ERRORS the bin_correlation.npz of the
fit that repeats it with the shared MIRI errors. The signal is a best fit of band_shapes.py with CS2 and the cloud held
below a top, or in a layer, less the same atmosphere without. Taking it out of the data moves the posterior mean by
-cov(parameter, spectrum) K signal, with K the inverse covariance of the data after its free offsets: exact for a linear
model, a rough estimate here. It is given with the errors of each fit, and with MIRI's covariance taken from the
simulated spectra. For each it also prints the mean chi-square of those noise spectra, 19 if the errors are right.
"""

import json
import sys
from pathlib import Path

import numpy as np

folder, obs_folder, rows_folder, posterior_file, new_errors = sys.argv[1], *map(Path, sys.argv[2:6])
SHARED = "/WASP-107b_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100_shared_err.csv"
here = Path(__file__).resolve().parent
sys.argv = ["", folder, "start_wasp107b.json", str(here.parents[2] / "data/inhouse_reductions") + SHARED, "1"]
import band_shapes as bs  # noqa: E402  (reads sys.argv)

GASES = {"CO": -2.62, "CO2": -3.58, "CH4": -6.5, "NH3": -12.0, "HCN": -12.0, "H2S": -3.73, "H2O": -1.82}
REST = {"ln_r": -0.01, "mass": 1.0, "log_r_mie": -3.0, "log_so2": -5.1}
TOP = GASES | REST | {"log_cloud": -2.45, "cloud_slope": 0.59, "t": 452.81, "log_mie": -3.75, "log_p_ceiling": -3.95}
LAYER = GASES | REST | {"CO": -2.72, "CO2": -3.62, "H2S": -3.69, "log_cloud": -2.26, "cloud_slope": 0.07, "t": 461.42}
LAYER |= {"log_mie": -3.1, "log_p_base": -3.59, "log_p_ceiling": -3.92}
MIXED = {"log_mie": -4.96, "log_p_base": 9, "log_p_ceiling": -99}  # the best fit with neither CS2 nor a top or layer

fit = bs.Fit({})
top, layer = fit.depth(TOP | {"CS2": -5.63}), fit.depth(LAYER | {"CS2": -5.64})
signals = {
    "CS2": top - fit.depth(TOP | {"CS2": -30.0}),
    "CS2 and the cloud's top": top - fit.depth(TOP | MIXED | {"CS2": -30.0}),
    "CS2 and the cloud's layer": layer - fit.depth(LAYER | MIXED | {"CS2": -30.0}),
}
fitted = bs.GROUP.astype(str) != "NRS2"  # the survey fit leaves NRS2 out

obs = np.load(obs_folder / "wasp107b.obs.npz")
group, sigma = obs["group"].astype(str), obs["sigma"] * 1e6
assert np.allclose(obs["wl"], bs.O["wl"][fitted])
rows = np.load(rows_folder / "wasp107b_rows.npz")
parts = [np.load(rows_folder / f"wasp107b_mu_{i}of3.npz") for i in range(3)]
k, mu = np.concatenate([m["k"] for m in parts]).astype(int), np.concatenate([m["mu"] for m in parts])
mu = mu * 1e6 if mu.mean() < 1 else mu
k, mu = k[np.isfinite(mu).all(1)], mu[np.isfinite(mu).all(1)]
theta, weight = rows["theta"][k], rows["iw"][k] / rows["iw"][k].sum()  # in the sampler's unbounded coordinates
posterior = np.load(posterior_file)
for i in range(theta.shape[1]):  # each parameter rises with its own coordinate alone
    order = np.argsort(posterior["u"][:, i])
    theta[:, i] = np.interp(theta[:, i], posterior["u"][order, i], posterior["theta"][order, i])

config = json.loads((obs_folder / "wasp107b.config.json").read_text())
names, reference = config["inferred_param_names"], config["offset_reference"]
offsets = np.array([group == q for q in dict.fromkeys(group) if q != reference], float).T
noise, miri = np.loadtxt(here / "miri_noise_wasp107b.csv", delimiter=","), group == "MIRI"
used = sigma[:, None] * obs["correlation"] * sigma
simulated = used.copy()
simulated[np.ix_(miri, miri)] = np.cov(noise.T) * (len(noise) - 1) / (len(noise) - miri.sum() - 2)
new = np.load(new_errors)
assert np.array_equal(new["group"], group)
assert np.allclose((new["wl_lo"] + new["wl_hi"]) / 2, obs["wl"], atol=1e-4)
repeated = new["sigma"][:, None] * new["correlation"] * new["sigma"] * (1e12 if new["sigma"].max() < 1 else 1)


def marginal(covariance):
    """Return the inverse covariance with the free offsets projected out, and each row's chi-square."""
    inv = np.linalg.inv(covariance)
    inv = inv - inv @ offsets @ np.linalg.solve(offsets.T @ inv @ offsets, offsets.T @ inv)
    e = obs["depth"] * 1e6 - mu
    return inv, np.einsum("ij,jk,ik->i", e, inv, e)


CASES = {"finished fit": used, "fit with the shared MIRI errors": repeated, "simulated MIRI errors": simulated}
chi2_used = marginal(used)[1]
print(
    "shift of the posterior mean if the signal were not in the data, in posterior sigma (and in the parameter's unit)"
)
for label, covariance in CASES.items():
    inv, chi2 = marginal(covariance)
    e, block, one = noise - noise.mean(0), np.linalg.inv(covariance[np.ix_(miri, miri)]), np.ones(miri.sum())
    block -= np.outer(block @ one, one @ block) / (one @ block @ one)
    alone = np.einsum("ij,jk,ik->i", e, block, e).mean()
    lw = np.log(weight + 1e-300) - 0.5 * (chi2 - chi2_used)
    w = np.exp(lw - lw.max())
    w /= w.sum()
    dt, dmu = theta - w @ theta, mu - w @ mu
    sd, cov = np.sqrt(w @ dt**2), (w[:, None] * dt).T @ dmu
    print(f"{label}: {1 / np.sum(w**2):.0f} effective rows, mean chi-square {w @ chi2:.1f}, noise {alone:.1f}")
    print("  mean and sigma:", "; ".join(f"{q} {m:.3f} {e:.3f}" for q, m, e in zip(names, w @ theta, sd, strict=True)))
    for name, signal in signals.items():
        shift = -cov @ inv @ (signal[fitted] * 1e6)
        print(
            f"  without {name}:",
            "; ".join(f"{q} {v / e:+.2f} ({v:+.3f})" for q, v, e in zip(names, shift, sd, strict=True)),
        )
