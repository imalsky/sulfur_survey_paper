"""Write the deep-bottom atmosphere files and vulcan3 configs of round 2.

Usage (from the vulcan-retrieval root): python scratch/deep_bottom/round2/make_inputs.py
Round 1's recipe (scratch/deep_bottom/fit_atm.py): fit a Guillot profile to the case's own 10-bar atmosphere file,
add rows below 10 bar at the file's own spacing with T from that profile shifted to meet the file's deepest row, and
Kzz 1e9 (the file's constant). 11 extra rows reach 100 bar, 22 reach 1000 bar. The vulcan3 grid keeps 11 layers per
decade: nz 100 at P_b 1e7, 111 at 1e8, 122 at 1e9 dyn/cm^2.
"""

import itertools
from pathlib import Path

import numpy as np
import yaml

from retrieval_framework import config_schema as C
from retrieval_framework.run_setup import load_spec

R2 = Path("scratch/deep_bottom/round2")
# case -> (spec, bottoms to write)
CASES = {
    "hatp12b": ("hatp12b_all", (1000,)),
    "toi1130b": ("toi1130b_all", (1000,)),
    "w39b": ("wasp39b_all", (100, 1000)),
    "tres4b": ("tres4b_all", (100, 1000)),
}
NZ = {100: 111, 1000: 122}
PB = {100: 1.0e8, 1000: 1.0e9}
N_EXTRA = {100: 11, 1000: 22}
ROUND1_ATM = {
    "hatp12b": "scratch/deep_bottom/configs/atm_HATP12b_Kzz_100bar.txt",
    "toi1130b": "scratch/deep_bottom/configs/atm_TOI1130b_Kzz_100bar.txt",
}


def main():
    """Write the extended atmosphere file and vulcan3 config of each case and bottom pressure."""
    first = True
    for case, (spec_name, bottoms) in CASES.items():
        cfg = load_spec(f"runs/survey/{spec_name}.yaml").cfg
        if first:
            C.export_network(cfg)
            from vulcan_forward import vulcan_chem  # noqa: F401  (x64 before exojax)

            first = False
        import jax
        import jax.numpy as jnp
        from retrieval_framework import tp_profile

        tpm = tp_profile.build_tp_model(cfg)
        vtext = Path(cfg.vulcan_cfg_name).read_text()
        vcfg = yaml.safe_load(vtext)
        atm = Path(vcfg["atm_file"])
        lines = atm.read_text().splitlines()
        tab = np.loadtxt(atm, skiprows=2)
        p_bar, T = tab[:, 0] / 1e6, tab[:, 1]
        assert np.all(tab[:, 2] == 1e9), atm
        assert abs(p_bar[0] - 10.0) < 1e-6, (atm, p_bar[0])
        assert vcfg["nz"] == 100 and float(vcfg["P_b"]) == 1.0e7, cfg.vulcan_cfg_name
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
        err, tp = errs[k], grid[k]
        step = np.log10(p_bar[0] / p_bar[1])
        shift = T[0] - float(tpm.eval(jnp.asarray(tp), jnp.asarray(p_bar[:1]))[0])
        for bottom in bottoms:
            n = N_EXTRA[bottom]
            p_new = p_bar[0] * 10 ** (step * np.arange(n, 0, -1))
            T_new = np.asarray(tpm.eval(jnp.asarray(tp), jnp.asarray(p_new))) + shift
            rows = [f"{p * 1e6:.4E}\t{t:.1f}\t 1.000E+09" for p, t in zip(p_new, T_new)]
            if case in ROUND1_ATM:  # the 100-bar rows must be round 1's own
                r1 = np.loadtxt(ROUND1_ATM[case], skiprows=2)[:11]
                mine = np.loadtxt(rows[-11:])
                print(
                    f"{case}: rows 10-100 bar against round 1: "
                    f"max|dP|/P {np.max(np.abs(mine[:, 0] / r1[:, 0] - 1)):.1e}, "
                    f"max|dT| {np.max(np.abs(mine[:, 1] - r1[:, 1])):.2f} K"
                )
            out_atm = R2 / "configs" / f"{atm.stem}_{bottom}bar.txt"
            atm_text = "\n".join(lines[:2] + rows + lines[2:]) + "\n"
            if not out_atm.exists() or out_atm.read_text() != atm_text:  # leave files in use untouched
                out_atm.write_text(atm_text)
            vt = vtext.replace(f"atm_file: {vcfg['atm_file']}", f"atm_file: {out_atm}")
            vt = vt.replace("nz: 100 ", f"nz: {NZ[bottom]} ")
            vt = vt.replace("P_b: 1.0e+07", f"P_b: {PB[bottom]:.1e}".replace("e+0", "e+0"))
            new = yaml.safe_load(vt)
            assert new["atm_file"] == str(out_atm) and new["nz"] == NZ[bottom] and float(new["P_b"]) == PB[bottom], vt
            out_cfg = R2 / "configs" / f"{Path(cfg.vulcan_cfg_name).stem}_{bottom}bar.yaml"
            if not out_cfg.exists() or out_cfg.read_text() != vt:
                out_cfg.write_text(vt)
            print(
                f"{case} {bottom} bar: file fit by Tirr {tp[0]:.1f} log10kappa {tp[1]} log10gamma {tp[2]} "
                f"Tint {tp[3]}: "
                f"max|dT| {err:.1f} K; added {p_new[-1]:.3g}-{p_new[0]:.3g} bar, T {T_new[-1]:.0f}-{T_new[0]:.0f} K "
                f"-> {out_atm}, {out_cfg}",
                flush=True,
            )


if __name__ == "__main__":
    main()
