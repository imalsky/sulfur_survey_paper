"""Find the Guillot profile behind each case's atmosphere file and write the 100-bar copy of the file.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/fit_atm.py
The file's 110 rows are kept as they are; 11 rows are added below 10 bar at the file's own spacing, with T from the
Guillot profile that best reproduces the file (shifted to meet its deepest row) and Kzz 1e9 cm^2/s, the file's
constant value.
"""

import itertools
from pathlib import Path

import numpy as np

from retrieval_framework.run_setup import load_spec
from retrieval_framework import config_schema as C

HERE = Path("scratch/deep_bottom")
CASES = {"w107b": "wasp107b_all", "toi1130b": "toi1130b_all", "hatp12b": "hatp12b_all"}
N_EXTRA = 11


def main():
    """Fit a Guillot profile to each case's atmosphere file and write the file extended to 100 bar."""
    for case, spec_name in CASES.items():
        cfg = load_spec(f"runs/survey/{spec_name}.yaml").cfg
        if case == "w107b":
            C.export_network(cfg)
            from vulcan_forward import vulcan_chem  # noqa: F401  (x64 before exojax)
        from retrieval_framework import tp_profile
        import jax
        import jax.numpy as jnp

        tpm = tp_profile.build_tp_model(cfg)
        atm = next(Path(f"data/survey/{case}").glob("atm_*_Kzz.txt"))
        lines = atm.read_text().splitlines()
        tab = np.loadtxt(atm, skiprows=2)
        p_bar, T = tab[:, 0] / 1e6, tab[:, 1]
        assert np.all(tab[:, 2] == 1e9)
        teq_s2 = cfg.prior_Tirr[0] / 0.4
        grid = np.array(
            list(
                itertools.product(
                    np.arange(0.5, 1.51, 0.01) * teq_s2,
                    np.arange(-3.5, 0.51, 0.25),
                    np.arange(-3.0, 0.31, 0.25),
                    np.arange(100.0, 801.0, 50.0),
                )
            )
        )
        ev = jax.jit(jax.vmap(lambda tp: tpm.eval(tp, jnp.asarray(p_bar))))
        Tm = np.concatenate([np.asarray(ev(jnp.asarray(grid[i : i + 20000]))) for i in range(0, len(grid), 20000)])
        errs = np.max(np.abs(Tm - T[None, :]), axis=1)
        k = int(np.argmin(errs))
        best = (errs[k], tuple(grid[k]))
        err, tp = best
        step = np.log10(p_bar[0] / p_bar[1])
        p_new = p_bar[0] * 10 ** (step * np.arange(N_EXTRA, 0, -1))
        # shifted to meet the file's deepest row, so the column has no step at 10 bar
        T_new = np.array(tpm.eval(jnp.asarray(tp), jnp.asarray(p_new)))
        T_new += T[0] - float(tpm.eval(jnp.asarray(tp), jnp.asarray(p_bar[:1]))[0])
        out = HERE / "configs" / f"{atm.stem}_100bar.txt"
        rows = [f"{p * 1e6:.4E}\t{t:.1f}\t 1.000E+09" for p, t in zip(p_new, T_new)]
        out.write_text("\n".join(lines[:2] + rows + lines[2:]) + "\n")
        print(
            f"{case}: file fit by Tirr {tp[0]:.1f} log10kappa {tp[1]} log10gamma {tp[2]} Tint {tp[3]}: "
            f"max|dT| {err:.1f} K; "
            f"added {p_new[-1]:.3g}-{p_new[0]:.3g} bar, T {T_new[-1]:.0f}-{T_new[0]:.0f} K -> {out}"
        )


if __name__ == "__main__":
    main()
