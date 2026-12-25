"""Best-fit chi-square with and without SO2, by least squares: the quick test behind ``literature.csv``.

    python refit.py free|equilibrium RUN_FOLDER START_FOLDER [--t-max K]

RUN_FOLDER is a run folder as ``code/so2_significance/gas_removal.py`` reads it, so the likelihood and the atmosphere
are the ones of the SO2 significance. ``free`` replaces its equilibrium gases and temperature profile with one mixing
ratio a gas and one temperature. START_FOLDER is the planet's finished retrieval; the fits start from its samples. The
ln B is a Laplace estimate: half the chi-square change plus ln(sqrt(2 pi) width / prior range) of log10 SO2.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code/so2_significance"))
from gas_removal import Case, sigma_from_ln_b  # noqa: E402  (needs the path above)

GASES = {"H2O": -1.8, "CO2": -3.5, "CO": -2.5, "CH4": -5.0, "H2S": -3.5, "NH3": -5.5, "HCN": -7.0}  # start, log10
H2_FRACTION = 0.8547  # of the gas left over, the rest is He (solar)
FROM_RUN = {"t_irr": "Tirr", "t_int": "Tint", "log_kappa": "log10kappa", "log_gamma": "log10gamma", "ln_r": "lnR0"}
FROM_RUN |= {"log_cloud": "log10kappa_cloud", "cloud_slope": "cloud_alpha"}
EQUILIBRIUM_ONLY = ("log_z", "c_to_o", "t_irr", "t_int", "log_kappa", "log_gamma")
N_STARTS = 3


def free_depth(case: Case, p: dict[str, float]) -> np.ndarray | None:
    """Return the binned depths of an isothermal atmosphere with one mixing ratio a gas."""
    c, model = case.config, case.model
    vmr = {g: 10.0 ** p[g] for g in GASES} | {"SO2": 10.0 ** p.get("log_so2", -np.inf)}
    heavy = sum(vmr.values())
    if heavy > 0.9:
        return None
    vmr |= {"H2": H2_FRACTION * (1 - heavy), "He": (1 - H2_FRACTION) * (1 - heavy)}
    mu = sum(x * model.molar_mass[g] for g, x in vmr.items())
    layers = np.ones(model.p_bar.size)
    gases = {g: vmr.get(g, 0.0) * layers for g in {*vmr, *model.gases}}
    gravity = c["tp_gravity_cgs"] * p["mass"] * np.exp(-2 * p["ln_r"])
    cloud = (p["log_cloud"], p["cloud_slope"])
    return model.depth(
        (p["T"] * layers, gases, mu * layers), c["rp_cm"] * np.exp(p["ln_r"]), gravity, c["rstar_cm"], cloud
    )


def fit(case: Case, box: dict, start: dict[str, float], free: bool) -> tuple[float, dict[str, float], np.ndarray]:
    """Return the chi-square, the parameters and their covariance (of the unit box) at the best fit from ``start``."""
    names = list(box)
    lo, hi = np.array(list(box.values())).T
    like = case.likelihood
    offsets = np.linalg.qr(like.units)[0] if like.units.size else np.zeros((like.y.size, 0))

    def residuals(u: np.ndarray) -> np.ndarray:
        p = dict(zip(names, lo + (hi - lo) * u, strict=True))
        depth = free_depth(case, p) if free else case.depth(p)
        if depth is None:
            return np.full(like.y.size + 1, 50.0)
        r = like.whiten @ (like.y - depth)
        return np.append(r - offsets @ (offsets.T @ r), (p["mass"] - 1) / case.config["prior_lnM_sigma"])

    u0 = np.clip((np.array([start[n] for n in names]) - lo) / (hi - lo), 0.003, 0.997)
    f = least_squares(residuals, u0, bounds=(0, 1), diff_step=2e-3, x_scale=0.1, max_nfev=16, ftol=1e-4, xtol=1e-4)
    covariance = np.linalg.inv(f.jac.T @ f.jac + 12 * np.eye(len(names)))  # 12: the variance of a flat prior is 1/12
    return 2 * f.cost, dict(zip(names, lo + (hi - lo) * f.x, strict=True)), covariance


def start_point(case: Case, posterior: Path, seed: int) -> dict[str, float]:
    """Return the finished retrieval's best sample (seed 0) or a random one, in the names used here."""
    rng = np.random.default_rng(seed)
    with np.load(posterior) as f:
        weight = np.exp(f["log_w"] - f["log_w"].max())
        i = np.argmax(f["log_l"]) if seed == 0 else rng.choice(weight.size, p=weight / weight.sum())
        row = dict(zip(f["param_names"].tolist(), f["theta"][i], strict=True))
    c = case.config
    p = {k: row[v] for k, v in FROM_RUN.items()} | {"mass": np.exp(row["lnM"]), "T": 0.7 * row["Tirr"] / 2**0.5}
    p["log_z"] = np.log10(c["baseline_metallicity_solar"]) + row["lnZ"] / np.log(10)
    p["c_to_o"] = 0.025 * np.exp(row["c_o"] - c["prior_c_o"][0])
    return p | {g: v + (rng.normal(0, 0.5) if seed else 0) for g, v in GASES.items()}


def main() -> None:
    """Fit from every start, each fit also from the other's best point, and print the lowest chi-squares."""
    a = argparse.ArgumentParser()
    a.add_argument("chemistry", choices=("free", "equilibrium"))
    a.add_argument("run", type=Path)
    a.add_argument("start", type=Path)
    a.add_argument("--t-max", type=float, default=2000.0)
    a = a.parse_args()
    case, free = Case(a.run), a.chemistry == "free"
    prior = case.prior(with_so2=True)
    box = {
        k: d.ppf([1e-4, 1 - 1e-4]) if k == "mass" else d.support() for k, d in zip(prior.keys, prior.dists, strict=True)
    }
    if free:
        box = {k: v for k, v in box.items() if k not in EQUILIBRIUM_ONLY} | {"T": (200.0, a.t_max)}
        box |= dict.fromkeys(GASES, (-12.0, -0.5))
    without = {k: v for k, v in box.items() if k != "log_so2"}
    found = {"with": [], "without": []}
    for seed in range(N_STARTS):
        s = start_point(case, a.start / "nautilus_posterior.npz", seed)
        first = fit(case, without, s, free)
        pair = [
            fit(case, box, p, free)
            for p in (first[1] | {"log_so2": -4.8}, s | {"log_so2": -4.3}, first[1] | {"log_so2": -11.0})
        ]
        best = min(pair, key=lambda f: f[0])
        found["with"].append(best)
        found["without"].append(min(first, fit(case, without, best[1], free), key=lambda f: f[0]))
    best, none = (min(v, key=lambda f: f[0]) for v in found.values())
    change, j, span = none[0] - best[0], list(box).index("log_so2"), np.ptp(box["log_so2"])
    width = min(best[2][j, j] ** 0.5, 12**-0.5) * span
    ln_b = change / 2 + np.log(width * (2 * np.pi) ** 0.5 / span)
    print(
        f"{a.run.name},{a.chemistry},{case.n_bins},{best[0]:.1f},{none[0]:.1f},{best[1]['log_so2']:.2f},{width:.2f},{ln_b:.1f},{sigma_from_ln_b(ln_b)}"
    )


if __name__ == "__main__":
    main()
