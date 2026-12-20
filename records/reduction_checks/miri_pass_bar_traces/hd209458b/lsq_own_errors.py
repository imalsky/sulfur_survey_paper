"""Read lsq_bins.csv: the bar of each variant on our light curves with the variant's own (white) errors, the
red-noise beta of each fit, and the error pattern of the four leaves (which columns carry the ramp's error spikes).

usage: python lsq_own_errors.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

from bins_and_leaves import NBIN, RAW, bar

HERE = Path(__file__).resolve().parent


def main() -> None:
    b = pd.read_csv(HERE / "lsq_bins.csv")
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    wave = b["wave_um"].to_numpy()
    pub_d, pub_e = leaves[:, 5], leaves[:, 6]
    names = sorted({c.rsplit("_depth_ppm", 1)[0] for c in b.columns if c.endswith("_depth_ppm")})
    print(
        "variant vs leaf 3 (column 6), own LSQ white errors: median frac2 ratio offset slope(sig) | beta median "
        "| bins beyond 2"
    )
    for n in names:
        d, e = b[f"{n}_depth_ppm"].to_numpy() / 1e6, b[f"{n}_err_ppm"].to_numpy() / 1e6
        r = bar(d, e, pub_d, pub_e, wave)
        out = [f"{w:.2f}({x:+.2f})" for w, x in zip(wave, r["resid"]) if abs(x) > 2]
        print(
            f"{n:15s} {r['median']:.3f} {r['frac2']:.2f} {r['ratio']:.3f} {r['offset_ppm']:7.1f} "
            f"{r['slope_ppm_um']:6.2f}({r['slope_sig']:.2f}) | {b[f'{n}_beta'].median():.2f} | {' '.join(out)}"
        )
    print("\nper bin beta, ours: control, cut10k; theirs: lin2000, cut10k")
    print(
        b[["wave_um", "O_control_beta", "O_cut10k_beta", "T_lin_beta", "T_cut10k_beta"]].to_string(
            index=False, float_format="%.2f"
        )
    )
    print("\nleaf errors (ppm) and ratios; bins where the record's r1 < 15 per day flagged *")
    r1 = np.asarray(pd.read_csv(HERE / "lsq_bins.csv")["T_repro_free_r1"])  # not the record's; printed for reference
    import xarray as xr

    rec_r1 = xr.open_dataset(
        RAW / "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc"
    ).systematic_coeff_r1.values[:NBIN]
    e = leaves[:, 2::2] * 1e6
    for i in range(NBIN):
        flag = "*" if rec_r1[i] < 15 else " "
        print(
            f"{wave[i]:.2f}{flag} "
            + " ".join(f"{x:6.1f}" for x in e[i])
            + f" | c2/c4 {e[i, 1] / e[i, 3]:.2f} c1/c3 {e[i, 0] / e[i, 2]:.2f} c1/c2 {e[i, 0] / e[i, 1]:.2f} "
            f"c3/c4 {e[i, 2] / e[i, 3]:.2f} | free r1 {r1[i]:.1f}"
        )
    spike = rec_r1 < 15
    for k in range(4):
        print(
            f"column {k + 1}: median error at the 4 flagged bins over the median of the rest "
            f"{np.median(e[spike, k]) / np.median(e[np.logical_not(spike), k]):.2f}"
        )
    # Error ratio decomposition, ours over theirs on the same settings
    for a, c in (("O_theirs_short", "T_cut10k"), ("O_theirs_lin", "T_lin"), ("O_control", "O_cut10k")):
        print(
            f"median err {a}/{c}: {np.median(b[f'{a}_err_ppm'] / b[f'{c}_err_ppm']):.3f}; rms ratio "
            f"{np.median(b[f'{a}_rms_ppm'] / b[f'{c}_rms_ppm']):.3f}"
        )
    print(
        f"median err O_theirs_short / leaf3: {np.median(b['O_theirs_short_err_ppm'] / (pub_e * 1e6)):.3f}; "
        f"T_cut10k / leaf3: {np.median(b['T_cut10k_err_ppm'] / (pub_e * 1e6)):.3f}; "
        f"prod / leaf3: {np.median(b['prod_err_ppm'] / (pub_e * 1e6)):.3f}"
    )


if __name__ == "__main__":
    main()
