"""Detection significance of SO2 in one transmission spectrum, by removing the gas and fitting again.

    python gas_removal.py RUN_FOLDER equilibrium|free OUT_FOLDER NPROC [--seed N]

RUN_FOLDER holds a retrieval's ``config.json`` and ``observations.npz``: the bins, errors, noise shared between bins,
planet and priors come from there. The same nested sampling runs twice, with a free SO2 amount and with no SO2. The
ratio of the two evidences is the Bayes factor, turned into sigma as in Trotta (2008). Rustamkulov et al. 2023
(arXiv:2211.10487) and Alderson et al. 2023 (arXiv:2211.10488) give the method. The atmosphere is ``atmosphere.py``:
``equilibrium`` gases on a Guillot temperature profile, as in those papers, or ``free``, one amount a gas and one
temperature.
"""

import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np
from atmosphere import DATA, N_LAYERS, T_RANGE_K, TransitModel, guillot_temperature
from scipy.optimize import brentq
from scipy.special import log_ndtr
from scipy.stats import norm

REVISION = 2  # raise it with any change of the model or the likelihood: older samples and results are then not reused
LOG10_SO2_PRIOR = (-12.0, -2.0)  # mixing ratio; the top is about all the sulfur of a gas at 300 x solar
LOG10_GAS_PRIOR = (-12.0, -0.5)  # mixing ratio of each other gas in the free fit
FREE_GASES = ("H2O", "CO", "CO2", "CH4", "NH3", "HCN", "H2S")
C_TO_O_PRIOR = (0.025, 1.2)  # uniform, as in the survey's retrievals
N_LIVE = 1000  # as in the survey's retrievals
N_EFF = 1000  # sampling error of about 0.03 on each evidence; a second seed tests for a missed mode
N_BATCH = 96  # fixed, so the number of processes does not change the result
PPM = 1e-6
FITS = ("with_SO2", "without_SO2")
CHEMISTRIES = ("equilibrium", "free")


def sigma_from_ln_b(ln_b: float) -> float | None:
    """Return the significance of a Bayes factor in favour of the gas, or None if it does not favour the gas.

    Trotta (2008), after Sellke et al. (2001): B = -1 / (e p ln p), with p the two-sided p-value of that sigma.
    """
    if ln_b <= 0:
        return None
    ln_p = brentq(lambda x: -1 - np.log(-x) - x - ln_b, -10 * ln_b - 100, -1)
    return float(brentq(lambda s: norm.logsf(s) + np.log(2) - ln_p, 0, 1e4))  # in logs, as p can underflow


class Likelihood:
    """Gaussian likelihood of the binned depths, with each group's free depth offset integrated over its prior.

    ``reference`` is the group that has no offset.
    """

    def __init__(
        self, observations: dict[str, np.ndarray], reference: str, offset_prior_ppm: tuple[float, float]
    ) -> None:
        self.y, sigma, self.group = observations["depth"], observations["sigma"], observations["group"].astype(str)
        correlation = observations["correlation"] if "correlation" in observations else np.eye(sigma.size)
        if np.any(correlation[self.group[:, None] != self.group]):
            raise ValueError("the errors are correlated between groups; the offsets are integrated one group at a time")
        chol = np.linalg.cholesky(sigma[:, None] * correlation * sigma)
        self.whiten = np.linalg.inv(chol)
        self.log_norm = -np.log(np.diag(chol)).sum() - 0.5 * sigma.size * np.log(2 * np.pi)
        self.lo, self.hi = (v * PPM for v in offset_prior_ppm)
        shifted = [g for g in dict.fromkeys(self.group) if g != reference]
        units = np.array([self.group == g for g in shifted], float).reshape(len(shifted), sigma.size)
        self.units = self.whiten @ units.T  # one whitened column per offset; no noise is shared between groups
        self.weight = (self.units**2).sum(axis=0)

    def __call__(self, model: np.ndarray) -> tuple[float, float]:
        """Return ln L and the chi-square at the best offsets inside their prior."""
        r = self.whiten @ (self.y - model)
        best = r @ self.units / self.weight
        least = r @ r - (self.weight * best**2).sum()
        chi2 = least + (self.weight * (best - np.clip(best, self.lo, self.hi)) ** 2).sum()
        root = np.sqrt(self.weight)
        a, b = root * (self.hi - best), root * (self.lo - best)
        flip = b > 0  # both limits in the upper tail
        upper, lower = log_ndtr(np.where(flip, -b, a)), log_ndtr(np.where(flip, -a, b))
        inside = upper + np.log1p(-np.exp(lower - upper))
        offsets = 0.5 * np.log(2 * np.pi / self.weight) - np.log(self.hi - self.lo) + inside
        return self.log_norm - 0.5 * least + offsets.sum(), chi2


class Case:
    """The spectrum of the run in ``folder``, with its planet's numbers, its priors and its model.

    ``chemistry`` is one of ``CHEMISTRIES``.
    """

    def __init__(self, folder: Path, chemistry: str) -> None:
        if chemistry not in CHEMISTRIES:
            raise ValueError(f"chemistry {chemistry!r} is not one of {CHEMISTRIES}")
        config = json.loads((folder / "config.json").read_text())
        with np.load(folder / "observations.npz") as f:
            observations = {k: f[k] for k in f.files}
        used = np.isfinite(observations["sigma"])
        if not used.all():
            raise ValueError(f"{folder}: {(~used).sum()} bins have no error; the retrieval would not have fitted them")
        if config["infer_noise_inflation"] or not config["infer_offsets"]:
            raise ValueError(f"{folder}: the likelihood here has free offsets and the errors as they are")
        self.config, self.n_bins, self.free = config, used.size, chemistry == "free"
        self.likelihood = Likelihood(observations, config["offset_reference"], config["prior_offset_ppm"])
        self.model = TransitModel(observations["wl_lo"], observations["wl_hi"], config["mie_species"])

    def prior(self, with_so2: bool) -> Any:
        """Return the nautilus prior; the two fits differ only in the SO2 amount."""
        from nautilus import Prior  # noqa: PLC0415  (the tests run without it)

        c = self.config
        prior = Prior()
        if with_so2:
            prior.add_parameter("log_so2", dist=LOG10_SO2_PRIOR)
        shared = {"ln_r": "prior_lnR0", "log_cloud": "prior_log10kappa_cloud", "cloud_slope": "prior_cloud_alpha"}
        if self.free:
            for gas in FREE_GASES:
                prior.add_parameter(gas, dist=LOG10_GAS_PRIOR)
            prior.add_parameter("t", dist=T_RANGE_K)
        else:
            baseline = np.log10(c["baseline_metallicity_solar"])
            prior.add_parameter("log_z", dist=tuple(baseline + np.array(c["prior_lnZ"]) / np.log(10)))
            prior.add_parameter("c_to_o", dist=C_TO_O_PRIOR)
            shared |= {"t_irr": "prior_Tirr", "t_int": "prior_Tint"}
            shared |= {"log_kappa": "prior_log10kappa", "log_gamma": "prior_log10gamma"}
        for name, key in shared.items():
            prior.add_parameter(name, dist=tuple(c[key]))
        prior.add_parameter("mass", dist=norm(1.0, c["prior_lnM_sigma"]))
        if c["mie_species"]:
            prior.add_parameter("log_mie", dist=tuple(c["prior_log10X_mie"]))
            prior.add_parameter("log_r_mie", dist=tuple(c["prior_log10r_mie"]))
        return prior

    def depth(self, p: dict[str, float]) -> np.ndarray | None:
        """Return the binned depths, or None where the model has no answer.

        That is a profile too hot or too cold, gases that add up to more than the whole, or an unbound atmosphere.
        """
        c = self.config
        if p["mass"] <= 0:
            return None
        so2 = 10.0 ** p.get("log_so2", -np.inf)
        if self.free:
            atmosphere = self.model.free_atmosphere({g: 10.0 ** p[g] for g in FREE_GASES} | {"SO2": so2}, p["t"])
            if atmosphere is None:
                return None
        else:
            temperature = guillot_temperature(
                self.model.p_bar, p["t_irr"], p["t_int"], p["log_kappa"], p["log_gamma"], c["tp_gravity_cgs"]
            )
            if temperature.min() < T_RANGE_K[0] or temperature.max() > T_RANGE_K[1]:
                return None
            atmosphere = self.model.atmosphere(p["log_z"], p["c_to_o"], temperature, so2)
        gravity = c["tp_gravity_cgs"] * p["mass"] * np.exp(-2 * p["ln_r"])
        radius = c["rp_cm"] * np.exp(p["ln_r"])
        mie = (p["log_mie"], p["log_r_mie"]) if c["mie_species"] else None
        depth = self.model.depth(atmosphere, radius, gravity, c["rstar_cm"], (p["log_cloud"], p["cloud_slope"]), mie)
        if depth is not None and not np.isfinite(depth).all():
            raise ValueError(f"the model gave a depth that is not finite at {p}")
        return depth

    def log_l(self, p: dict[str, float]) -> float:
        """Return ln L, minus infinity where the model has no answer."""
        depth = self.depth(p)
        return -np.inf if depth is None else self.likelihood(depth)[0]


def fit(case: Case, name: str, out: Path, nproc: int, seed: int) -> dict[str, Any]:
    """Sample one of the two fits and return its evidence, best fit and posterior ranges."""
    from nautilus import Sampler  # noqa: PLC0415  (the tests run without it)

    start = time.time()
    prior = case.prior(with_so2=name == "with_SO2")
    # Given a number, nautilus starts the pool itself and each process inherits the model. Given a pool, it would send
    # the model's 1 GB with every batch.
    sampler = Sampler(
        prior, case.log_l, n_live=N_LIVE, n_batch=N_BATCH, pool=(nproc, None), seed=seed, filepath=out / f"{name}.hdf5"
    )
    if not sampler.run(n_eff=N_EFF, discard_exploration=True, verbose=False):
        raise RuntimeError(f"{out / name}: the sampler stopped before it converged")
    sampler.pool_l.pool.terminate()
    points, log_w, log_l = sampler.posterior()
    np.savez(out / f"{name}.npz", points=points, log_w=log_w, log_l=log_l, names=np.array(prior.keys))
    best = dict(zip(prior.keys, points[np.argmax(log_l)], strict=True))
    weight = np.exp(log_w - log_w.max())
    order = np.argsort(points, axis=0)
    ranges = {}
    for i, key in enumerate(prior.keys):
        cumulative = np.cumsum(weight[order[:, i]]) / weight.sum()
        ranges[key] = [float(v) for v in np.interp([0.16, 0.5, 0.84], cumulative, points[order[:, i], i])]
    return {
        "ln_z": float(sampler.log_z),
        "best_chi2": float(case.likelihood(case.depth(best))[1]),
        "best": {k: float(v) for k, v in best.items()},
        "posterior_16_50_84": ranges,
        "n_eff": float(sampler.n_eff),
        "n_like": int(sampler.n_like),
        "hours": (time.time() - start) / 3600,
    }


def fingerprint(run_folder: Path, chemistry: str) -> str:
    """Return a digest of all that sets a result.

    These are the spectrum, the run's settings, the gas table, the chemistry and ``REVISION``.
    """
    digest = hashlib.sha256(f"{REVISION} {chemistry}".encode())
    for path in (run_folder / "observations.npz", run_folder / "config.json", DATA / "chemistry_table.npz"):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def main() -> None:
    """Fit one spectrum with and without SO2 and write ``result.json``."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run_folder", type=Path)
    parser.add_argument("chemistry", choices=CHEMISTRIES)
    parser.add_argument("out_folder", type=Path)
    parser.add_argument("nproc", type=int)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    args.out_folder.mkdir(parents=True, exist_ok=True)
    digest = fingerprint(args.run_folder, args.chemistry)
    stamp, made_by = args.out_folder / "fingerprint.txt", f"{digest} seed {args.seed}"
    if not stamp.exists() or stamp.read_text() != made_by:
        for old in (*args.out_folder.glob("*_SO2.hdf5"), *args.out_folder.glob("*_SO2.npz")):
            old.unlink()  # samples of another spectrum or setting
        stamp.write_text(made_by)
    case = Case(args.run_folder, args.chemistry)
    fits = {name: fit(case, name, args.out_folder, args.nproc, args.seed) for name in FITS}
    ln_b = fits["with_SO2"]["ln_z"] - fits["without_SO2"]["ln_z"]
    describe = ["git", "-C", str(Path(__file__).resolve().parent), "describe", "--always", "--dirty"]
    settings = {"log10_so2_prior": LOG10_SO2_PRIOR, "n_live": N_LIVE, "n_eff": N_EFF, "n_layers": N_LAYERS}
    result = {
        "run": args.run_folder.name,
        "chemistry": args.chemistry,
        "ln_b": ln_b,
        "sigma": sigma_from_ln_b(ln_b),
        "n_bins": case.n_bins,
        "fits": fits,
        "settings": settings | {"seed": args.seed},
        "fingerprint": digest,
        "commit": subprocess.run(describe, capture_output=True, text=True, check=True).stdout.strip(),
    }
    (args.out_folder / "result.json").write_text(json.dumps(result, indent=1) + "\n")
    chi2 = " and ".join(f"{fits[name]['best_chi2']:.1f} {name}" for name in FITS)
    label = f"{result['run']}, {args.chemistry} gases, {case.n_bins} bins"
    print(f"{label}: ln B {ln_b:.2f}, sigma {result['sigma']}, best chi-square {chi2}")


if __name__ == "__main__":
    main()
