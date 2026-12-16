"""Control: 68 layers at the 7 bar grid's log spacing (one layer below 7 bar) against 67 layers at 7 bar.

RT only, from the saved column.npz. Writes rt_bottom_control.npz beside this file.
"""

from __future__ import annotations

import time

import numpy as np

import measure as m  # imports forward.config, then vulcan_chem before exojax_rt

import jax.numpy as jnp
from vulcan_forward import constants, exojax_rt, interp_map


def main() -> None:
    """Compare the 67-layer and 68-layer RT grids on the saved column and write rt_bottom_control.npz."""
    t0 = time.time()
    col = np.load(m.HERE / "column.npz")
    chem = m.vc.build_chem_model(m.PROFILE, chem_extras=("s_o",))  # for sidx and masses; no solve
    p_chem = np.asarray(chem.p_bar)
    if not np.array_equal(p_chem, col["p_bar"]) or not np.array_equal(np.asarray(chem.T_base), col["T_base"]):
        raise SystemExit("rebuilt chemistry grid or T_base differs from column.npz")

    n0 = m.PROFILE["art_nlayer"]
    lo_top, lo_btm = np.log10(constants.ART_PTOP_BAR), np.log10(m.PBTM_BASE_BAR)
    dlog = (lo_btm - lo_top) / (n0 - 1)
    pbtm_68 = float(10.0 ** (lo_btm + dlog))
    print(f"[grid] 7 bar d log10 P = {dlog!r}; 68-layer bottom = {pbtm_68!r} bar")

    y = col["y"]
    gas = np.ones(chem.ni)
    for sp, i in chem.sidx.items():
        if sp.endswith(("_l_s", "_l", "_s")):
            gas[int(i)] = 0.0
    y_gas = y * gas[None, :]
    ymix = y_gas / y_gas.sum(axis=1, keepdims=True)
    mmw = ymix @ np.asarray(chem.species_masses)
    T_chem = col["T_base"]
    bins = m.load_bins()

    spectra, grids = [], []
    for pbtm, nlay in ((m.PBTM_BASE_BAR, n0), (pbtm_68, n0 + 1)):
        rt = exojax_rt.build_rt_model({**m.PROFILE, "art_pbtm_bar": pbtm, "art_nlayer": nlay})
        to_art = interp_map.make_to_art(p_chem, rt.p_art_bar)
        depth = np.asarray(
            rt.transmission_depth_r(
                {k: to_art(jnp.asarray(ymix[:, chem.sidx[constants.MOLECULES[k]["vulcan"]]])) for k in rt.molecules},
                to_art(jnp.asarray(ymix[:, chem.sidx[constants.BULK_H2_VULCAN]])),
                to_art(jnp.asarray(T_chem)),
                to_art(jnp.asarray(mmw)),
                0.0,
                vmr_he=to_art(jnp.asarray(ymix[:, chem.sidx["He"]])),
                cloud=None,
                lnM=0.0,
            )
        )
        if not np.all(np.isfinite(depth)):
            raise SystemExit(f"non-finite depth at {pbtm!r} bar, {nlay} layers")
        spectra.append(m.bin_matrix(rt.nu_edges, bins["lo"], bins["hi"]) @ depth)
        grids.append(np.asarray(rt.p_art_bar))
        print(f"[rt] {nlay} layers, bottom {pbtm!r}: ART P max {grids[-1].max()!r} bar")

    shared = np.max(np.abs(np.log10(grids[1][:n0]) - np.log10(grids[0])))
    print(f"[grid] max |log10 P| difference over the 67 shared layers = {shared:.3e}")
    ref = np.load(m.HERE / "rt_bottom.npz")
    print(
        f"[check] 67-layer 7 bar spectrum vs rt_bottom.npz: max |diff| = "
        f"{1e6 * np.max(np.abs(spectra[0] - ref['depth_7bar'])):.3e} ppm"
    )

    d = spectra[1] - spectra[0]
    ppm, z = 1e6 * d, d / bins["sigma"]
    i, j = int(np.argmax(np.abs(ppm))), int(np.argmax(np.abs(z)))
    print(f"[result] {len(d)} bins; 68 layers at {pbtm_68:.6g} bar minus 67 layers at 7 bar")
    print(f"[result] max |diff| = {abs(ppm[i]):.4f} ppm (signed {ppm[i]:+.4f}) at {bins['wl'][i]:.4f} um")
    print(f"[result] max |diff|/sigma = {abs(z[j]):.5f} (signed {z[j]:+.5f}) at {bins['wl'][j]:.4f} um")
    print(f"[result] median |diff| = {np.median(np.abs(ppm)):.4f} ppm; mean diff {np.mean(ppm):+.4f} ppm")
    for k in range(len(d)):
        print(f"[bin] {bins['wl'][k]:.4f} um  diff {ppm[k]:+.4f} ppm  {z[k]:+.5f} sigma")
    np.savez(
        m.HERE / "rt_bottom_control.npz",
        wl_um=bins["wl"],
        wl_lo_um=bins["lo"],
        wl_hi_um=bins["hi"],
        sigma=bins["sigma"],
        depth_7bar_67=spectra[0],
        depth_68=spectra[1],
        pbtm_68_bar=pbtm_68,
    )
    print(f"[done] wall {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
