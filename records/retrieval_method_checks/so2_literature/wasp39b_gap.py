"""Why our SO2 significance on the published WASP-39b spectra is higher than the papers': the tests behind notes.md.

    python wasp39b_gap.py released CASES RESULT       the G395H paper's own models against ours, by band
    python wasp39b_gap.py priors RESULT_FOLDER        ln B under other SO2 priors, from saved samples
    python wasp39b_gap.py grid CASES CASE NPROC OUT   quick fits on the G395H paper's grid nodes, fixed profiles
    python wasp39b_gap.py h2s CASES NPROC             PRISM with more H2S than equilibrium
    python wasp39b_gap.py full CASES CASE KIND NPROC OUT   evidences; KIND is grey or paper

CASES is the folder ``code/so2_significance/published_wasp39b.py`` writes, RESULT a ``result.json`` of
``gas_removal.py`` on it and RESULT_FOLDER its folder.
"""

import json
import pickle
import sys
from multiprocessing import get_context
from pathlib import Path

import h5py
import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code/so2_significance"))
import gas_removal  # noqa: E402  (needs the path above)
from gas_removal import Case  # noqa: E402

RELEASE = ROOT / "records/published_spectra/raw/zenodo_7185300/unpacked/G395H_paper_data"
# The grid of Alderson et al. 2023, Extended Data Table 2 (PICASO).
LOG_Z = np.log10([0.1, 0.3, 1, 3, 10, 30, 50, 100])
C_TO_O = np.array([0.229, 0.458, 0.687, 0.916])
T_INT = np.array([100.0, 200.0, 300.0])
REDISTRIBUTION = np.array([0.4, 0.5])  # 0.5 is full
T_IRR = 1166 * 2**0.5  # K, for full redistribution
# The paper's profiles are not in its release, so Guillot profiles stand in: t_irr, t_int, log kappa, log gamma.
PROFILES = {
    f"f{f}_gamma{10**g:.1f}": (T_IRR * (f / 0.5) ** 0.25, 100.0, -2.0, g) for f in (0.5, 0.4) for g in (-1.0, -0.4, 0.0)
} | {"ours": (1260.0, 400.0, -2.9, -1.35)}  # near the median of our own fit
BOX = {"ln_r": (-0.1, 0.1), "log_cloud": (-6, 2), "cloud_slope": (-1, 12), "log_so2": (-12, -2)}
START = {"ln_r": -0.005, "cloud_slope": 2.0, "log_so2": -5.0}
BANDS_UM = (2.7, 3.0, 3.4, 3.72, 3.9, 4.2, 4.5, 4.7, 5.3)


class ArraysOnly(pickle.Unpickler):
    """Read numpy arrays and nothing else from a downloaded pickle."""

    ALLOWED = (("numpy", "ndarray"), ("numpy", "dtype"), ("numpy.core.multiarray", "_reconstruct"))

    def find_class(self, module: str, name: str) -> object:
        """Refuse every other class."""
        if (module, name) not in self.ALLOWED:
            raise pickle.UnpicklingError(f"{module}.{name} is not an array")
        return super().find_class(module, name)


def released(cases: Path, result: Path) -> None:
    """Print chi-square by band of the paper's best models with and without SO2 and of ours."""
    case = Case(cases / "w39b_g395h", "equilibrium")
    y, error = case.likelihood.y, 1 / np.diag(case.likelihood.whiten)
    with np.load(cases / "w39b_g395h/observations.npz") as f:
        wl = (f["wl_lo"] + f["wl_hi"]) / 2
    with (RELEASE / "4_THEORY/fitted-models-PICASO-7Sep2022-Batalha-Fig4.pk").open("rb") as f:
        theirs = ArraysOnly(f, encoding="latin1").load()["cldy"]
    without = np.loadtxt(RELEASE / "4_THEORY/fitted-model-spectrum-WASP-39b-PICASO-eq-Batalha-Fig3.txt", delimiter=",")
    ours = json.loads(result.read_text())["fits"]
    models = {
        "paper with": np.interp(wl, *_ascending(*theirs["full_spec"][:2])),
        "paper without": np.interp(wl, *_ascending(*without.T[:2])),
        "ours with": case.depth(ours["with_SO2"]["best"]),
        "ours without": case.depth(ours["without_SO2"]["best"]),
    }
    chi2 = {k: ((y - m) / error) ** 2 for k, m in models.items()}
    print("band_um", *chi2, sep=",")
    for lo, hi in zip(BANDS_UM, BANDS_UM[1:], strict=False):
        band = (wl >= lo) & (wl < hi)
        print(f"{lo}-{hi}", *(f"{c[band].sum():.1f}" for c in chi2.values()), sep=",")
    print("all", *(f"{c.sum():.1f}" for c in chi2.values()), sep=",")


def _ascending(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(x)
    return np.asarray(x)[order], np.asarray(y)[order]


def priors(folder: Path) -> None:
    """Print ln B for priors flat in log10 SO2 over other ranges, by reweighting the samples of the fit with SO2."""
    ln_b = json.loads((folder / "result.json").read_text())["ln_b"]
    with np.load(folder / "with_SO2.npz") as f:
        x = f["points"][:, f["names"].tolist().index("log_so2")]
        weight = np.exp(f["log_w"] - f["log_w"].max())
    weight /= weight.sum()
    used = np.ptp(gas_removal.LOG10_SO2_PRIOR)
    for lo, hi in ((-12, -2), (-12, -4), (-12, -1), (-15, -2), (-10, -3), (-8, -3), (-7, -4)):
        inside = weight[(x > lo) & (x < hi)].sum()
        print(f"{lo} to {hi}: ln B {ln_b + np.log(inside * used / (hi - lo)):.2f}")


def quick_fit(case: Case, node: tuple[str, float, float], sloped: bool, so2: bool) -> tuple[float, dict[str, float]]:
    """Return the best chi-square at one grid node, with the radius, the cloud and SO2 free."""
    profile, log_z, c_to_o = node
    fixed = dict(zip(("t_irr", "t_int", "log_kappa", "log_gamma"), PROFILES[profile], strict=True))
    fixed |= {"log_z": log_z, "c_to_o": c_to_o, "mass": 1.0, "cloud_slope": 0.0}
    names = ["ln_r", "log_cloud"] + ["cloud_slope"] * sloped + ["log_so2"] * so2
    lo, hi = np.array([BOX[n] for n in names], float).T

    def residuals(u: np.ndarray) -> np.ndarray:
        depth = case.depth(fixed | dict(zip(names, lo + (hi - lo) * u, strict=True)))
        y = case.likelihood.y
        return np.full(y.size, 50.0) if depth is None else case.likelihood.whiten @ (y - depth)

    fits = []
    for log_cloud in (-3.0, -1.5):
        start = START | {"log_cloud": log_cloud}
        u0 = (np.array([start[n] for n in names]) - lo) / (hi - lo)
        fits.append(least_squares(residuals, u0, bounds=(0, 1), diff_step=2e-3, x_scale=0.05, max_nfev=25, ftol=1e-5))
    best = min(fits, key=lambda f: f.cost)
    return 2 * best.cost, dict(zip(names, (lo + (hi - lo) * best.x).tolist(), strict=True))


def _run(job: tuple) -> tuple[float, dict[str, float]]:
    return quick_fit(CASE, *job)


def grid(cases: Path, name: str, nproc: int, out: Path) -> None:
    """Fit every node with a grey and a sloped cloud, with and without SO2, and write the best of each setup."""
    global CASE  # noqa: PLW0603  (the workers inherit the opacities)
    CASE = Case(cases / name, "equilibrium")
    nodes = [(p, z, c) for p in PROFILES for z in LOG_Z for c in C_TO_O]
    jobs = [(node, sloped, so2) for node in nodes for sloped in (False, True) for so2 in (True, False)]
    with get_context("fork").Pool(nproc) as pool:
        chi2 = dict(zip(jobs, (f[0] for f in pool.imap(_run, jobs)), strict=True))
    lines = ["spectrum,profile,cloud,chi2_with_so2,chi2_without_so2"]
    for profile in PROFILES:
        for sloped in (False, True):
            best = [
                min(v for j, v in chi2.items() if j[0][0] == profile and j[1:] == (sloped, s)) for s in (True, False)
            ]
            lines.append(f"{name},{profile},{'sloped' if sloped else 'grey'},{best[0]:.1f},{best[1]:.1f}")
    out.write_text("\n".join(lines) + "\n")


class MoreH2S:
    """The equilibrium table with its H2S multiplied by ``factor``."""

    def __init__(self, table: object, factor: float) -> None:
        self.table, self.factor = table, factor

    def __call__(self, *state: object) -> tuple[dict[str, np.ndarray], np.ndarray]:
        """Return the gases and the mean molar mass, as the table does."""
        vmr, mmw = self.table(*state)
        return vmr | {"H2S": vmr["H2S"] * self.factor}, mmw


def _run_h2s(job: tuple) -> float:
    factor, profile, so2 = job
    table = CASE.model.chemistry
    CASE.model.chemistry = MoreH2S(table, factor)
    try:
        return quick_fit(CASE, (profile, 1.0, 0.687), False, so2)[0]
    finally:
        CASE.model.chemistry = table


def h2s(cases: Path, nproc: int) -> None:
    """Print what SO2 and H2S each add on PRISM at 10 x solar and C/O 0.687, near the paper's best fit."""
    global CASE  # noqa: PLW0603  (the workers inherit the opacities)
    CASE = Case(cases / "w39b_prism", "equilibrium")
    factors, profiles = (0.0, 1.0, 3.0, 10.0, 30.0), ("f0.5_gamma0.4", "f0.4_gamma0.1")
    jobs = [(k, p, s) for k in factors for p in profiles for s in (True, False)]
    with get_context("fork").Pool(nproc) as pool:
        chi2 = dict(zip(jobs, pool.map(_run_h2s, jobs, chunksize=1), strict=True))
    print("profile,h2s_factor,half_chi2_gain_from_so2,half_chi2_gain_from_h2s")
    for p in profiles:
        for k in factors:
            gain = (chi2[k, p, False] - chi2[k, p, True]) / 2, (chi2[0.0, p, True] - chi2[k, p, True]) / 2
            print(f"{p},{k:g},{gain[0]:.1f},{gain[1]:.1f}")


class Grey(Case):
    """The survey's model with a cloud whose opacity does not change with wavelength."""

    def prior(self, with_so2: bool) -> object:
        """Return the survey's prior without the cloud slope."""
        prior = super().prior(with_so2)
        i = prior.keys.index("cloud_slope")
        del prior.keys[i], prior.dists[i]
        return prior

    def depth(self, p: dict[str, float]) -> np.ndarray | None:
        """Return the binned depths."""
        return super().depth(p | {"cloud_slope": 0.0})


class Paper(Case):
    """The paper's parameters: the nearest grid node, a radius, an opaque cloud deck; profiles stand in for its own."""

    def __init__(self, folder: Path, chemistry: str) -> None:
        super().__init__(folder, chemistry)
        self.radii, self.top_bar = self.model.rt.calculate_transit_radii, 1.0
        self.model.rt.calculate_transit_radii = lambda **k: self.radii(opaque_cloud_top_pressure=self.top_bar, **k)

    def prior(self, with_so2: bool) -> object:
        """Return flat priors over the grid; the SO2 range is that of PICASO's public template."""
        from nautilus import Prior  # noqa: PLC0415

        ranges = {"log_z": (-1.0, 2.0), "c_to_o": (0.229, 0.916), "t_int": (100.0, 300.0), "f": (0.4, 0.5)}
        ranges |= {"ln_r": (-0.1, 0.1), "log_top": (-6.0, 1.0)} | ({"log_so2": (-12.0, -4.0)} if with_so2 else {})
        prior = Prior()
        for name, limits in ranges.items():
            prior.add_parameter(name, dist=limits)
        return prior

    def depth(self, p: dict[str, float]) -> np.ndarray | None:
        """Return the binned depths at the nearest node."""

        def near(nodes: np.ndarray, x: float) -> float:
            return float(nodes[np.argmin(abs(nodes - x))])

        self.top_bar = 10.0 ** p["log_top"]
        q = {"log_z": near(LOG_Z, p["log_z"]), "c_to_o": near(C_TO_O, p["c_to_o"]), "t_int": near(T_INT, p["t_int"])}
        q |= {"t_irr": T_IRR * (near(REDISTRIBUTION, p["f"]) / 0.5) ** 0.25, "log_kappa": -2.0, "log_gamma": -0.4}
        q |= {"ln_r": p["ln_r"], "mass": 1.0, "log_cloud": -30.0, "cloud_slope": 0.0}
        return super().depth(q | {k: v for k, v in p.items() if k == "log_so2"})


def full(cases: Path, name: str, kind: str, nproc: int, out: Path) -> None:
    """Sample both fits with a changed model and write their evidences."""
    out.mkdir(parents=True, exist_ok=True)
    case = {"grey": Grey, "paper": Paper}[kind](cases / name, "equilibrium")
    fits = {k: gas_removal.fit(case, k, out, nproc, 1) for k in gas_removal.FITS}
    ln_b = fits["with_SO2"]["ln_z"] - fits["without_SO2"]["ln_z"]
    result = {"ln_b": ln_b, "sigma": gas_removal.sigma_from_ln_b(ln_b), "fits": fits}
    (out / "result.json").write_text(json.dumps(result, indent=1) + "\n")


def main() -> None:
    """Run the test named first on the command line."""
    test, a = sys.argv[1], sys.argv[2:]
    if test == "released":
        released(Path(a[0]), Path(a[1]))
    elif test == "priors":
        priors(Path(a[0]))
    elif test == "grid":
        grid(Path(a[0]), a[1], int(a[2]), Path(a[3]))
    elif test == "h2s":
        h2s(Path(a[0]), int(a[1]))
    elif test == "full":
        full(Path(a[0]), a[1], a[2], int(a[3]), Path(a[4]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
