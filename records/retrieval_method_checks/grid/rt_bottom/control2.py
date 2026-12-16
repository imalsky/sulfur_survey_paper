"""Layer-count controls at fixed bottom: 67 vs 101 layers to 7.0 bar and to 10.0 bar, RT only from column.npz.

Also runs each grid on a uniform column (one T, one composition, one mmw, the column means over 1e-3..10 bar), so a
spacing effect from the RT itself is separated from how the profiles are sampled. Writes rt_bottom_layers.npz.
"""

from __future__ import annotations

import time

import numpy as np

import measure as m  # imports forward.config, then vulcan_chem before exojax_rt

import jax.numpy as jnp
from vulcan_forward import constants, exojax_rt, interp_map

GRIDS = ((67, 7.0), (101, 7.0), (67, 10.0), (101, 10.0))


def stats(label: str, d: np.ndarray, bins: dict[str, np.ndarray]) -> None:
    """Print the largest, median and mean difference d (depth units) in ppm and in units of the bin error."""
    ppm, z = 1e6 * d, d / bins["sigma"]
    i, j = int(np.argmax(np.abs(ppm))), int(np.argmax(np.abs(z)))
    print(
        f"[result] {label}: max |diff| {abs(ppm[i]):.4f} ppm (signed {ppm[i]:+.4f}) at {bins['wl'][i]:.4f} um; "
        f"max |diff|/sigma {abs(z[j]):.5f} (signed {z[j]:+.5f}) at {bins['wl'][j]:.4f} um; "
        f"median |diff| {np.median(np.abs(ppm)):.4f} ppm; mean {np.mean(ppm):+.4f} ppm"
    )


def main() -> None:
    """Run the four layer-count and bottom grids on the real and the uniform column and write rt_bottom_layers.npz."""
    t0 = time.time()
    col = np.load(m.HERE / "column.npz")
    chem = m.vc.build_chem_model(m.PROFILE, chem_extras=("s_o",))  # for sidx and masses; no solve
    p_chem = np.asarray(chem.p_bar)
    if not np.array_equal(p_chem, col["p_bar"]) or not np.array_equal(np.asarray(chem.T_base), col["T_base"]):
        raise SystemExit("rebuilt chemistry grid or T_base differs from column.npz")

    y = col["y"]
    gas = np.ones(chem.ni)
    for sp, i in chem.sidx.items():
        if sp.endswith(("_l_s", "_l", "_s")):
            gas[int(i)] = 0.0
    y_gas = y * gas[None, :]
    ymix = y_gas / y_gas.sum(axis=1, keepdims=True)
    mmw = ymix @ np.asarray(chem.species_masses)
    T_chem = col["T_base"]
    # Uniform column: the means over the part of the column the transit sees most, 1e-3..10 bar.
    deep = (p_chem >= 1e-3) & (p_chem <= 10.0)
    ymix_u = np.broadcast_to(ymix[deep].mean(axis=0), ymix.shape)
    T_u = np.full_like(T_chem, T_chem[deep].mean())
    mmw_u = np.full_like(mmw, mmw[deep].mean())
    print(f"[uniform] T {T_u[0]:.2f} K, mmw {mmw_u[0]:.4f} amu")
    bins = m.load_bins()

    real, unif, B_ref = {}, {}, None
    for nlay, pbtm in GRIDS:
        rt = exojax_rt.build_rt_model({**m.PROFILE, "art_pbtm_bar": pbtm, "art_nlayer": nlay})
        to_art = interp_map.make_to_art(p_chem, rt.p_art_bar)
        B = m.bin_matrix(rt.nu_edges, bins["lo"], bins["hi"])
        if B_ref is None:
            B_ref = B
        elif not np.array_equal(B, B_ref):
            raise SystemExit("binning matrix differs between grids")

        def run(ym: np.ndarray, T: np.ndarray, mw: np.ndarray, rt=rt, to_art=to_art) -> np.ndarray:
            dep = np.asarray(
                rt.transmission_depth_r(
                    {k: to_art(jnp.asarray(ym[:, chem.sidx[constants.MOLECULES[k]["vulcan"]]])) for k in rt.molecules},
                    to_art(jnp.asarray(ym[:, chem.sidx[constants.BULK_H2_VULCAN]])),
                    to_art(jnp.asarray(T)),
                    to_art(jnp.asarray(mw)),
                    0.0,
                    vmr_he=to_art(jnp.asarray(ym[:, chem.sidx["He"]])),
                    cloud=None,
                    lnM=0.0,
                )
            )
            if not np.all(np.isfinite(dep)):
                raise SystemExit(f"non-finite depth on {nlay} layers to {pbtm} bar")
            return B_ref @ dep

        real[(nlay, pbtm)] = run(ymix, T_chem, mmw)
        unif[(nlay, pbtm)] = run(np.ascontiguousarray(ymix_u), T_u, mmw_u)
        print(
            f"[rt] {nlay} layers to {pbtm} bar: d log10 P {np.diff(np.log10(rt.p_art_bar)).mean():.5f}, "
            f"mean depth {1e6 * real[(nlay, pbtm)].mean():.2f} ppm"
        )

    ref = np.load(m.HERE / "rt_bottom.npz")
    print(
        f"[check] 67 to 7 bar vs rt_bottom.npz depth_7bar: max |diff| "
        f"{1e6 * np.max(np.abs(real[(67, 7.0)] - ref['depth_7bar'])):.3e} ppm; 67 to 10 bar vs depth_deep: "
        f"{1e6 * np.max(np.abs(real[(67, 10.0)] - ref['depth_deep'])):.3e} ppm"
    )

    for name, spec in (("real column", real), ("uniform column", unif)):
        stats(f"(b) {name}, 101 minus 67 layers, to 7.0 bar", spec[(101, 7.0)] - spec[(67, 7.0)], bins)
        stats(f"(c) {name}, 101 minus 67 layers, to 10.0 bar", spec[(101, 10.0)] - spec[(67, 10.0)], bins)
        stats(f"(stretch) {name}, 67 layers, 10.0 minus 7.0 bar", spec[(67, 10.0)] - spec[(67, 7.0)], bins)
        stats(f"(stretch) {name}, 101 layers, 10.0 minus 7.0 bar", spec[(101, 10.0)] - spec[(101, 7.0)], bins)

    np.savez(
        m.HERE / "rt_bottom_layers.npz",
        wl_um=bins["wl"],
        wl_lo_um=bins["lo"],
        wl_hi_um=bins["hi"],
        sigma=bins["sigma"],
        **{f"depth_{n}_{p:g}bar": real[(n, p)] for n, p in GRIDS},
        **{f"uniform_{n}_{p:g}bar": unif[(n, p)] for n, p in GRIDS},
    )
    print(f"[done] wall {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
