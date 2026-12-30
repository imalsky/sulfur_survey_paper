"""Starspots and the detector effect on TrES-4b, HAT-P-11b and LTT 9779b, by reweighting 120 posterior draws of each final fit.

From the vulcan-retrieval root, on CPU:
    python added_planets.py WORK spectra CASE     spectra of the draws (DRAWS/CASE_NNN.npz, solved again from cold), to WORK/CASE/
    python added_planets.py WORK shifts           both tests; writes WORK/shifts_added_planets.csv
The run folders of these three hold no gas columns here, so the draws' own new solutions are used. The tests are those of tests.py `spots` and
of planets.py in nirspec_ramp/mode_test (G395H at the mean loss of the measured planets).
"""

import dataclasses
import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MODES = HERE.parents[1] / "reduction_checks/unexplained_features/nirspec_ramp/mode_test/planets.py"
DRAWS = Path("scratch/excess/draws")
RADIUS_STEP = 2e-3  # in ln R0
BATCH = 9
CASES = ("tres4b", "hatp11b", "ltt9779b")
HOSTS = {"tres4b": (6200.0, 4.06, "F9"), "hatp11b": (4653.0, 4.663, "K4"), "ltt9779b": (5443.0, 4.35, "G8")}  # Teff (K), log g, row of the cover table


def spectra(work: Path, case: str) -> None:
    """Depths of the draws in the fitted bins, and their change per unit of ln R0."""
    from retrieval_framework import config_schema, hardware
    from retrieval_framework.nautilus_report import config_from_json

    run, out = Path(f"output/survey/{case}_all_nautilus"), work / case
    out.mkdir(parents=True, exist_ok=True)
    draws = [z for f in sorted(DRAWS.glob(f"{case}_[0-9][0-9][0-9].npz")) if (z := np.load(f))["ok"].all()]
    theta, gas = (np.concatenate([z[k] for z in draws]).astype(np.float64) for k in ("theta", "Y"))
    cfg = config_from_json(run / "config.json")
    cfg = dataclasses.replace(cfg, out_dir=out.resolve(), obs_dir=Path("data/survey", case).resolve(), cold_lanes=1)
    config_schema.export_network(cfg)
    hardware.choose_solver()
    import jax.numpy as jnp
    from retrieval_framework import pipeline

    pipe = pipeline.build_pipeline(cfg)

    def depths(rows: np.ndarray) -> np.ndarray:
        parts = []
        for i in range(0, len(rows), BATCH):
            q = np.minimum(np.arange(i, i + BATCH), len(rows) - 1)
            parts.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(gas[q]), jnp.asarray(rows[q]))))
            print(case, i, len(rows), flush=True)
        return np.concatenate(parts)[: len(rows)].astype(np.float64)

    mu, moved = depths(theta), theta.copy()
    moved[:, list(pipe.names).index("lnR0")] += RADIUS_STEP
    np.savez(out / "mu.npz", mu=mu, radius_row=np.arange(len(mu)), dmu=(depths(moved) - mu) / RADIUS_STEP)
    np.savez(out / "rows.npz", theta=theta, names=list(pipe.names), iw=np.ones(len(mu)), log_l=np.concatenate([z["log_l"] for z in draws]))


def load(path: Path, stop: str) -> types.ModuleType:
    """The functions of a script, without its run."""
    m = types.ModuleType(path.stem)
    m.__file__ = str(path)
    exec(compile(path.read_text().split(stop)[0], m.__file__, "exec"), m.__dict__)
    return m


def shifts(work: Path) -> None:
    """Both tests on the three planets."""
    import pandas as pd
    from retrieval_framework import stellar

    modes = load(MODES, "\nCASES = ")
    tests = modes.T
    tests.DRAWS = work
    tests.radius_slopes = lambda rows, z: (z["dmu"], 0.0)  # computed for every draw
    grid = stellar.load_grid(stellar.grid_path())
    for case in CASES:
        f = tests.Fit(case)
        o, detector = f.obs, np.array([g.split("_")[0] for g in f.group])
        print(f"{case}: {f.good.sum()} draws; ln L again minus the fit's: median {np.median(f.miss):.2f}, largest {f.miss.max():.2f}; S/C sd {f.sd[0]:.2f}")
        depth = o["depth"].copy()
        for g in ("NRS1", "NRS2"):
            k = detector == g
            depth[k] += modes.change(case, g, 0)(o["wl"][k]) / 100 * o["depth"][k]
            print(f"   {g}: {1e6 * (depth - o['depth'])[k].min():+.0f} to {1e6 * (depth - o['depth'])[k].max():+.0f} ppm")
        f.record("modes", "NIRSpec", 1.0, f.weigh(f.log_l(depth=depth)))
        teff, logg, row = HOSTS[case]
        star, snr = (tests.S.bin_log_s(grid, o, logg), teff, grid.teff_k), (o["depth"] / o["sigma"]) ** 2
        for name, cover in (("typical", tests.S.COVER[row][0]), ("typical +1 sigma", tests.S.COVER[row][1])):
            e = tests.factor(*star, 0.01 * cover, 0.418 * teff + 1620.0)
            e /= e @ snr / snr.sum()
            print(f"   {name}: {cover} % spots, up to {1e6 * np.abs((e - 1) * o['depth']).max():.0f} ppm beside a grey change")
            f.record("spots", name, 1.0, f.weigh(f.log_l(eps=e)))
    pd.DataFrame(tests.table).drop(columns="pass").round(5).to_csv(work / "shifts_added_planets.csv", index=False)


if __name__ == "__main__":
    work = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "spectra":
        spectra(work, sys.argv[3])
    else:
        shifts(work)
