"""Binned WASP-39b transit depth at the survey nominal state, RT bottom 7 bar against the deepest admissible bottom.

Run from the vulcan-retrieval root, on one CPU, with the root .env loaded. Writes rt_bottom.npz beside this file.
"""

from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path

import numpy as np

import retrieval_framework.forward.config  # noqa: F401  hands the engine its data root; imports no jax
import vulcan_forward.vulcan_chem as vc  # must precede exojax_rt

import jax
import jax.numpy as jnp
from vulcan_forward import constants, exojax_rt, interp_map

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PBTM_BASE_BAR = 7.0
WL_LO_UM, WL_HI_UM, MAX_BIN_R = 2.87, 5.10, 200.0
DATA = REPO / "data" / "cm24_wasp39b"
FILES = ("G395H_NRS1_R100.csv", "G395H_NRS2_R100.csv")

PROFILE = {
    "network": "thermo/SNCHO_photo_network_2025.txt",
    "atom_list": ["H", "O", "C", "N", "S"],
    "vulcan_cfg_name": "data/survey/w39b/W39b.yaml",
    "nz": 100,
    "use_photo": True,
    "yconv_cri": 0.01,
    "count_max": 5000,
    "dt_max": 1.0e11,
    "cfg_overrides": {"rtol": 0.2, "ini_update_photo_frq": 1, "final_update_photo_frq": 1},
    "kzz_mode": "scale",
    "co_mode": "fixed_O",
    "molecules": ["H2O", "CO2", "CO", "CH4", "SO2", "HCN", "C2H2", "H2S", "NH3", "OCS", "SH", "SO"],
    "nu_min": 1900.0,
    "nu_max": 9900.0,
    "art_nlayer": 67,
    "art_pbtm_bar": PBTM_BASE_BAR,
    "p_ref_bar": 1.0e-3,
    "rp_cm": 9.546962e9,
    "rstar_cm": 6.532623e10,
    "gs_cgs": 390.58,
}


def git_state(path: Path) -> str:
    """Return the HEAD commit and the modified tracked files of the git repository at `path`."""
    git = ["git", "--no-optional-locks", "-C", str(path)]
    head = subprocess.run([*git, "rev-parse", "HEAD"], capture_output=True, text=True)
    st = subprocess.run([*git, "status", "--porcelain", "-uno"], capture_output=True, text=True)
    if head.returncode or st.returncode:
        return "unknown (git failed)"
    files = [ln[3:] for ln in st.stdout.splitlines()]
    return f"{head.stdout.strip()}, modified tracked files: {files or 'none'}"


def load_bins() -> dict[str, np.ndarray]:
    """The case's bins: centre inside the window, width-based R at most MAX_BIN_R, depth sigma 2 rprs mean(err)."""
    rows = [np.genfromtxt(DATA / f, delimiter=",", skip_header=1)[:, :7] for f in FILES]
    a = np.concatenate(rows)
    wl, lo, hi, rprs, el, eh = (a[:, i] for i in range(1, 7))
    lo, hi = np.minimum(lo, hi), np.maximum(lo, hi)
    sigma = 2.0 * rprs * 0.5 * (np.abs(el) + np.abs(eh))
    keep = (wl >= WL_LO_UM) & (wl <= WL_HI_UM)
    n_window = int(keep.sum())
    whole = int(np.sum(keep & (lo >= WL_LO_UM) & (hi <= WL_HI_UM)))
    r_width = wl / (hi - lo)
    fine = keep & (r_width > MAX_BIN_R)
    keep &= ~fine
    print(
        f"[bins] {n_window} centres in {WL_LO_UM}-{WL_HI_UM} um ({whole} wholly inside); "
        f"dropped {int(fine.sum())} finer than R {MAX_BIN_R:g} at {np.round(wl[fine], 4).tolist()}; "
        f"kept {int(keep.sum())}"
    )
    edge = keep & ~((lo >= WL_LO_UM) & (hi <= WL_HI_UM))
    print(f"[bins] kept bins not wholly inside the window: {np.round(wl[edge], 4).tolist()}")
    bad = keep & ~(np.isfinite(sigma) & (sigma > 0) & (hi > lo) & np.isfinite(rprs))
    if bad.any():
        raise ValueError(f"bad bins (sigma, edges or depth) at {wl[bad].tolist()} um")
    o = np.argsort(wl[keep])
    return {k: v[keep][o] for k, v in (("wl", wl), ("lo", lo), ("hi", hi), ("depth_obs", rprs**2), ("sigma", sigma))}


def bin_matrix(nu_edges: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Overlap-in-wavelength weights [n_bin, n_band], rows summing to 1; refuses a bin the bands do not cover."""
    wl_e = constants.UM_PER_CM / np.asarray(nu_edges, dtype=np.float64)
    b_lo, b_hi = np.minimum(wl_e[:-1], wl_e[1:]), np.maximum(wl_e[:-1], wl_e[1:])
    ov = np.clip(np.minimum(hi[:, None], b_hi[None, :]) - np.maximum(lo[:, None], b_lo[None, :]), 0.0, None)
    cover = ov.sum(axis=1) / (hi - lo)
    if np.any(np.abs(cover - 1.0) > 1e-9):
        raise ValueError(f"native bands cover bins only partly: coverage {cover}")
    return ov / ov.sum(axis=1, keepdims=True)


def deepest_bottom(p_chem: np.ndarray) -> float:
    """Step down from the chemistry bottom, one ulp at a time, until interp_map accepts the ART grid."""
    pbtm = float(p_chem.max())
    for _ in range(64):
        art = exojax_rt.ArtTransPure(
            pressure_top=constants.ART_PTOP_BAR, pressure_btm=pbtm, nlayer=PROFILE["art_nlayer"], integration="simpson"
        )
        try:
            interp_map.make_to_art(p_chem, np.asarray(art.pressure))
            return pbtm
        except ValueError as err:
            if "ART grid bottom" not in str(err):
                raise
            pbtm = float(np.nextafter(pbtm, 0.0))
    raise SystemExit("no admissible bottom within 64 ulps of the chemistry bottom")


def main() -> None:
    """Compute the binned transit depth with the 7 bar and the deepest admissible RT bottom and write rt_bottom.npz."""
    t0 = time.time()
    print(f"[git] vulcan-forward {git_state(REPO.parent / 'vulcan-forward')}")
    print(f"[git] vulcan-retrieval {git_state(REPO)}")
    print(f"[env] {sorted((k, v) for k, v in os.environ.items() if k.startswith(('VULCAN3_', 'JAX_', 'XLA_')))}")
    print(f"[jax] {jax.__version__} devices {jax.devices()}")

    chem = vc.build_chem_model(PROFILE, chem_extras=("s_o",))
    p_chem = np.asarray(chem.p_bar)
    p_deep = float(p_chem.max())
    print(f"[chem] built {time.time() - t0:.1f}s; nz {chem.nz}, ni {chem.ni}; p {p_chem.min():.3e}-{p_deep!r} bar")

    pbtm_deep = deepest_bottom(p_chem)
    print(f"[grid] deepest admissible art_pbtm_bar = {pbtm_deep!r} bar (chemistry bottom {p_deep!r})")

    # Everything cheap that can refuse runs before the solve.
    bins = load_bins()
    models = []
    for pbtm in (PBTM_BASE_BAR, pbtm_deep):
        t2 = time.time()
        rt = exojax_rt.build_rt_model({**PROFILE, "art_pbtm_bar": pbtm})
        to_art = interp_map.make_to_art(p_chem, rt.p_art_bar)
        B = bin_matrix(rt.nu_edges, bins["lo"], bins["hi"])
        models.append((pbtm, rt, to_art, B))
        print(
            f"[rt] art_pbtm_bar={pbtm!r}: {rt.nu_grid.size} bands, ART P {rt.p_art_bar.min():.3e}-"
            f"{rt.p_art_bar.max()!r} bar (<= chem bottom: {bool(rt.p_art_bar.max() <= p_deep)}), "
            f"d log10 P {np.diff(np.log10(rt.p_art_bar)).mean():.5f}, built {time.time() - t2:.1f}s"
        )

    theta = jnp.zeros(3 + 1 + 1)  # lnZ, c_o, lnKzz, s_o, uniform T offset (K)
    t1 = time.time()
    y, cd = chem.converged_y(theta, return_conv_diag=True)
    y = np.asarray(jax.block_until_ready(y))
    print(f"[chem] solve {time.time() - t1:.1f}s")
    for name, val in cd._asdict().items():
        print(f"[conv] {name} = {np.asarray(val)}")
    if not bool(np.asarray(cd.conv_normal)):
        raise SystemExit("[conv] conv_normal is False at the nominal state: stopping, no spectrum computed")
    np.savez(HERE / "column.npz", y=y, p_bar=p_chem, T_base=np.asarray(chem.T_base))

    gas = np.ones(chem.ni)
    for sp, i in chem.sidx.items():
        if sp.endswith(("_l_s", "_l", "_s")):
            gas[int(i)] = 0.0
    print(f"[gas] condensed columns dropped: {sorted(sp for sp, i in chem.sidx.items() if gas[int(i)] == 0.0)}")
    y_gas = y * gas[None, :]
    ymix = y_gas / y_gas.sum(axis=1, keepdims=True)
    mmw = ymix @ np.asarray(chem.species_masses)
    T_chem = np.asarray(chem.T_base) + 0.0  # tp_eval=None: baseline T plus the zero offset

    native, binned, wl_native = [], [], None
    for pbtm, rt, to_art, B in models:
        col = {m: chem.sidx[constants.MOLECULES[m]["vulcan"]] for m in rt.molecules}
        T_art = to_art(jnp.asarray(T_chem))
        depth = rt.transmission_depth_r(
            {m: to_art(jnp.asarray(ymix[:, c])) for m, c in col.items()},
            to_art(jnp.asarray(ymix[:, chem.sidx[constants.BULK_H2_VULCAN]])),
            T_art,
            to_art(jnp.asarray(mmw)),
            0.0,
            vmr_he=to_art(jnp.asarray(ymix[:, chem.sidx["He"]])),
            cloud=None,
            lnM=0.0,
        )
        depth = np.asarray(depth)
        if not np.all(np.isfinite(depth)):
            raise SystemExit(f"non-finite native depth at art_pbtm_bar={pbtm!r}")
        native.append(depth)
        binned.append(B @ depth)
        wl_native = np.asarray(rt.wl_um)
        print(
            f"[rt] art_pbtm_bar={pbtm!r}: T_art {float(T_art[0]):.1f}-{float(T_art[-1]):.1f} K, "
            f"mean binned depth {1e6 * binned[-1].mean():.1f} ppm (data {1e6 * bins['depth_obs'].mean():.1f})"
        )

    d = binned[1] - binned[0]
    ppm = 1e6 * d
    z = d / bins["sigma"]
    i, j = int(np.argmax(np.abs(ppm))), int(np.argmax(np.abs(z)))
    win = (wl_native >= WL_LO_UM) & (wl_native <= WL_HI_UM)
    dn = 1e6 * (native[1] - native[0])[win]
    print(f"[result] {len(d)} bins; deep bottom minus 7 bar")
    print(f"[result] max |diff| = {abs(ppm[i]):.3f} ppm (signed {ppm[i]:+.3f}) at {bins['wl'][i]:.4f} um")
    print(
        f"[result] max |diff|/sigma = {abs(z[j]):.4f} (signed {z[j]:+.4f}) at {bins['wl'][j]:.4f} um, "
        f"sigma there {1e6 * bins['sigma'][j]:.1f} ppm"
    )
    print(f"[result] median |diff| = {np.median(np.abs(ppm)):.3f} ppm; mean diff {np.mean(ppm):+.3f} ppm")
    print(
        f"[result] native bands in window: {win.sum()}, max |diff| {np.abs(dn).max():.3f} ppm, "
        f"min {dn.min():+.3f}, max {dn.max():+.3f}"
    )
    for k in range(len(d)):
        print(
            f"[bin] {bins['wl'][k]:.4f} um  7bar {1e6 * binned[0][k]:.2f}  deep {1e6 * binned[1][k]:.2f}"
            f"  diff {ppm[k]:+.3f} ppm  {z[k]:+.4f} sigma"
        )
    np.savez(
        HERE / "rt_bottom.npz",
        wl_um=bins["wl"],
        wl_lo_um=bins["lo"],
        wl_hi_um=bins["hi"],
        sigma=bins["sigma"],
        depth_7bar=binned[0],
        depth_deep=binned[1],
        pbtm_bar=np.asarray([m[0] for m in models]),
        p_chem_deep_bar=p_deep,
        conv_normal=bool(np.asarray(cd.conv_normal)),
    )
    print(f"[done] wall {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
