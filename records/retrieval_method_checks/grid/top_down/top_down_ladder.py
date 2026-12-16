"""Model-top convergence of a case's forward.

Chemistry and RT grids both end at the model top, the P_t of the case's vulcan3 config
(interp_map refuses a clamped top). This script writes a second vulcan3 config with both
grids one decade lower (P_t x 10) at the same layers per decade, solves the chemistry there, and
compares the R=100 binned depth with the case's.

    python top_down_ladder.py --spec runs/<case>/<name>.yaml --out <result>.json

PASS gate: |Delta binned depth| < _artifact.GATE_PPM (25 ppm).
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
from pathlib import Path

import numpy as np

# PYTHONSAFEPATH strips the script's own directory from sys.path in some
# sandboxes, so be explicit rather than relying on it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import _artifact


def binned_depth(chem, rt, constants, interp_map):
    """Solve the baseline column and return the RT wavelengths (um, ascending) and transit depths."""
    import jax.numpy as jnp

    to_art = interp_map.make_to_art(chem.p_bar, rt.p_art_bar)
    y = chem.converged_y(jnp.zeros(4, dtype=jnp.float64))
    ymix = y / jnp.sum(y, axis=1, keepdims=True)
    he, h2 = chem.sidx["He"], chem.sidx[constants.BULK_H2_VULCAN]
    vmr = {k: to_art(ymix[:, chem.sidx[constants.MOLECULES[k]["vulcan"]]]) for k in rt.molecules}
    d = rt.transmission_depth(
        vmr,
        to_art(ymix[:, h2]),
        to_art(jnp.asarray(chem.T_base)),
        to_art(ymix @ chem.species_masses),
        vmr_he=to_art(ymix[:, he]),
    )
    wl = np.asarray(rt.wl_um, np.float64)
    o = np.argsort(wl)
    return wl[o], np.asarray(d, np.float64)[o]


def main() -> int:
    """Solve the case with the model top one decade lower and compare the binned depth with the case's."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stdout)
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True, help="the run specification whose case to test")
    ap.add_argument("--out", required=True, help="the JSON file to write; its folder also gets the variant config")
    args = ap.parse_args()
    from dataclasses import replace

    from retrieval_framework import config_schema as C, provenance

    cfg, _ = _artifact.spec_case(args.spec)
    out = Path(args.out)
    C.export_network(cfg)  # before vulcan3 is imported
    from vulcan_forward import constants
    from vulcan_forward import interp_map

    # import order matters: vulcan_chem before exojax
    from vulcan_forward import vulcan_chem
    from vulcan_forward import exojax_rt

    # The case is the specification, its band included.
    prod = cfg.profile()
    edges = _artifact.make_r_bins(1e4 / cfg.nu_max, 1e4 / cfg.nu_min, _artifact.BIN_R)

    chem = vulcan_chem.build_chem_model(prod)
    rt = exojax_rt.build_rt_model(prod)
    p_top, p_btm = float(np.min(chem.p_bar)), float(np.max(chem.p_bar))
    wl, d = binned_depth(chem, rt, constants, interp_map)
    b_prod = _artifact.bin_trapz(wl, d, edges)
    nz = int(chem.nz)
    print(f"[topP] case: model top {p_top:.0e} bar, nz={nz}, art_nlayer={prod['art_nlayer']}", flush=True)

    # One decade lower on both grids, same layers per decade. The lowered rung is a whole second vulcan3 config:
    # the case's, with its own nz and top.
    f = (np.log10(p_btm / p_top) - 1.0) / np.log10(p_btm / p_top)
    results = out.parent
    results.mkdir(parents=True, exist_ok=True)
    case_x = provenance.write_case_variant(
        cfg.vulcan_cfg_name,
        results / f"{out.stem}_vulcan_cfg_lowered.yaml",
        nz=round(float(nz * f)),
        P_t=float(provenance.run_case(cfg.vulcan_cfg_name)["P_t"]) * 10.0,
    )
    ext = replace(cfg, vulcan_cfg_name=str(case_x), art_nlayer=round(float(prod["art_nlayer"] * f))).profile()
    t0 = time.time()
    chem_x = vulcan_chem.build_chem_model(ext)
    rt_x = exojax_rt.build_rt_model(ext)
    wl, d = binned_depth(chem_x, rt_x, constants, interp_map)
    b_ext = _artifact.bin_trapz(wl, d, edges)
    print(
        f"[topP] lowered: model top {ext['art_ptop_bar']:.0e} bar, nz={int(chem_x.nz)}, "
        f"art_nlayer={ext['art_nlayer']} ({time.time() - t0:.0f}s)",
        flush=True,
    )

    dppm = _artifact.worst_ppm(b_ext, b_prod)
    centres = np.sqrt(edges[:-1] * edges[1:])
    ibin = int(np.nanargmax(np.abs(b_ext - b_prod)))
    print(f"[topP] case grid p_bar: bottom {np.max(chem.p_bar):.3e}, top {np.min(chem.p_bar):.3e}", flush=True)
    print(f"[topP] lowered grid p_bar: bottom {np.max(chem_x.p_bar):.3e}, top {np.min(chem_x.p_bar):.3e}", flush=True)
    print(f"[topP] max at wavelength {centres[ibin]:.4f} um (bin {ibin})", flush=True)
    np.savez(out.with_suffix(".npz"), edges=edges, case=b_prod, lowered=b_ext)
    ok = bool(dppm < _artifact.GATE_PPM)
    msg = (
        f"PASS -- the {p_top:.0e} bar model top is converged at the quoted precision"
        if ok
        else f"FAIL -- the {p_top:.0e} bar model top is NOT converged; a lower top changes "
        "the binned depth beyond the gate"
    )
    print(f"\nmax |Delta binned depth| = {dppm:.2f} ppm  (gate {_artifact.GATE_PPM} ppm)")
    print(f"\nVERDICT: {msg}")
    _artifact.emit(
        name=out.stem,
        title="Model top: the case's against one decade lower on both grids",
        measurements=[
            {
                "name": f"case ({p_top:.0e} bar) vs lowered ({p_top * 10:.0e} bar) model top",
                "value": f"{dppm:.2f} ppm",
                "value_raw": float(dppm),
                "unit": "ppm",
                "gate": f"< {_artifact.GATE_PPM} ppm",
                "decisive": True,
                "passed": ok,
            }
        ],
        status="PASS" if ok else "FAIL",
        summary=msg,
        resolved_config={"case": prod, "extended": ext},
        out_dir=results,
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
