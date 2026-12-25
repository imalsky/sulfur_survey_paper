"""Write the table of equilibrium gas abundances that the SO2 fits read.

    python chemistry_table.py OUT.npz

Gas-phase equilibrium of H, He, C, N, O and S from VULCAN 3's own solver, on a grid of metallicity, C/O, temperature
and pressure. Metallicity scales O, N and S together against solar values, and C follows from C/O.
"""

import sys
from multiprocessing import get_context
from pathlib import Path

import numpy as np

NETWORK = "thermo/SNCHO_photo_network_2025.txt"
ATOMS = ["H", "O", "C", "N", "S"]
# Gases whose opacity the fit uses, and their names in the network. SO2 is not here: the fit sets its amount.
GASES = {
    "H2O": "H2O",
    "CO": "CO",
    "CO2": "CO2",
    "CH4": "CH4",
    "NH3": "NH3",
    "HCN": "HCN",
    "H2S": "H2S",
    "C2H2": "C2H2",
    "OCS": "COS",
}
LOG10_Z = np.linspace(-1.0, 2.5, 15)  # metallicity, x solar
# Dense about 1, where the oxygen left over from CO changes the gases by orders of magnitude.
C_TO_O = np.array([
    *(0.025, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.93, 0.95, 0.965, 0.975, 0.983, 0.989, 0.994, 0.998),
    *(1.0, 1.002, 1.006, 1.011, 1.017, 1.025, 1.035, 1.05, 1.07, 1.1, 1.15, 1.2),
])  # fmt: skip
T_K = np.arange(200.0, 3001.0, 50.0)
LOG10_P_BAR = np.linspace(-8.0, 1.0, 19)
MIN_VMR = 1e-30  # floor before the log


def solve_metallicity(z: float) -> tuple[np.ndarray, np.ndarray]:
    """Return log10 mixing ratios [C/O, T, P, gas] and the mean molar mass [C/O, T, P] at one metallicity, x solar."""
    from vulcan_forward.vulcan_chem import select_network  # noqa: PLC0415  (each process sets the network first)

    select_network(NETWORK, ATOMS)
    import jax  # noqa: PLC0415  (after the network is set)
    import jax.numpy as jnp  # noqa: PLC0415  (after the network is set)
    from vulcan3 import composition, ini_abun  # noqa: PLC0415  (after the network is set)
    from vulcan3.config import default_config  # noqa: PLC0415  (after the network is set)
    from vulcan3.paths import resolve_data_path  # noqa: PLC0415  (after the network is set)

    cfg = default_config()
    solar = ini_abun.read_abundances(resolve_data_path(str(cfg.fastchem_solar_abundance_file)))
    elements = ini_abun.seed_elements(cfg)
    column = [list(composition.species).index(s) for s in (*GASES.values(), "H2", "He")]
    p_bar = jnp.asarray(10.0 ** LOG10_P_BAR[::-1])  # the solver starts at the high-pressure end
    temperatures = jnp.asarray(np.repeat(T_K[:, None], LOG10_P_BAR.size, axis=1))
    solve = jax.jit(jax.vmap(lambda t, b: ini_abun.eq_seed(t, p_bar, b, cfg), in_axes=(0, None)))

    log_x, mmw = [], []
    for c_to_o in C_TO_O:
        ratio = {**solar, **{a: solar[a] * z for a in ("O", "N", "S")}, "C": solar["O"] * z * c_to_o}
        x = np.asarray(solve(temperatures, jnp.asarray([ratio[a] for a in elements])))[:, ::-1]
        if not np.isfinite(x).all():
            raise RuntimeError(f"no equilibrium somewhere at metallicity {z:.3g} x solar and C/O {c_to_o}")
        log_x.append(np.log10(np.maximum(x[..., column], MIN_VMR)))
        mmw.append(x @ composition.species_mass)
    return np.array(log_x), np.array(mmw)


def main(out: Path) -> None:
    """Solve every node, one process per metallicity, and save the table."""
    with get_context("spawn").Pool(LOG10_Z.size) as pool:
        log_x, mmw = zip(*pool.map(solve_metallicity, 10.0**LOG10_Z, chunksize=1), strict=True)
    grid = {"log10_z": LOG10_Z, "c_to_o": C_TO_O, "t_k": T_K, "log10_p_bar": LOG10_P_BAR}
    np.savez(out, **grid, log10_x=np.array(log_x), mmw=np.array(mmw), names=np.array([*GASES, "H2", "He"]))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
