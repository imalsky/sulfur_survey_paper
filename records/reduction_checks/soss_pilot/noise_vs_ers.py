"""Point-to-point scatter of our Stage 3 light curves against the published supreme-SPOON time series, same bins.

usage: noise_vs_ers.py ORDER
The ERS data synthesis (Zenodo 10161743) holds the supreme-SPOON extracted spectra that Carter et al. 2024 fitted.
For every CM24 bin and for the white range, both pipelines' fluxes are summed over the bin, normalised, and the
robust point-to-point scatter (1.4826 MAD of first differences / sqrt 2) is taken; a transit changes it little.
Also printed: the photon-noise floor of our extraction (electrons), and the mean ERS/our-scatter ratio.
Writes results/noise_vs_ers_o<order>.csv.
"""

import glob
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def p2p(lc: np.ndarray) -> float:
    """Return the robust point-to-point scatter of a light curve, relative to its median."""
    d = np.diff(lc / np.nanmedian(lc))
    return float(1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d))) / np.sqrt(2))


def binned(flux: np.ndarray, wave: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """Sum the flux of each integration over the wavelengths in [lo, hi)."""
    sel = (wave >= lo) & (wave < hi)
    return np.nansum(flux[:, sel], axis=1)


def main() -> None:
    """Compute and print our scatter against the published one per bin, and write the table."""
    order = int(sys.argv[1])
    spec = glob.glob("/scratch/imalsky/soss_pilot/w39b/Stage3/*/*/S3_*_SpecData.h5")[0]
    with h5py.File(spec, "r") as f:
        k = list(f["order"][:]).index(order)
        ours, ow = f["optspec"][:, :, k], f["wave_1d"][:, k]
    with h5py.File(HERE / "published" / "ers_ts" / f"NIRISS_SOSS_Order{order}_Spectra.h5", "r") as f:
        ers, ew = f["optspec"][:], f["wave_1d"][:]
    bins = pd.read_csv(HERE / "published" / f"w39b_cm24_o{order}.csv")
    rows = []
    for lo, hi in [(bins.wave_low.min(), bins.wave_hig.max())] + list(zip(bins.wave_low, bins.wave_hig)):
        a, b = binned(ours, ow, lo, hi), binned(ers, ew, lo, hi)
        rows.append(
            {
                "wave_low": lo,
                "wave_hig": hi,
                "p2p_ours_ppm": 1e6 * p2p(a),
                "p2p_ers_ppm": 1e6 * p2p(b),
                "photon_ours_ppm": 1e6 / np.sqrt(np.nanmedian(a)),
            }
        )
    t = pd.DataFrame(rows)
    t["ours_over_ers"] = t.p2p_ours_ppm / t.p2p_ers_ppm
    t["ours_over_photon"] = t.p2p_ours_ppm / t.photon_ours_ppm
    (HERE / "results").mkdir(exist_ok=True)
    t.to_csv(HERE / "results" / f"noise_vs_ers_o{order}.csv", index=False)
    w = t.iloc[0]
    print(
        f"order {order} white {w.wave_low:.3f}-{w.wave_hig:.3f} um: ours {w.p2p_ours_ppm:.0f} ppm, ERS "
        f"{w.p2p_ers_ppm:.0f} ppm, our photon floor {w.photon_ours_ppm:.0f} ppm"
    )
    c = t.iloc[1:]
    print(
        f"bins: median ours/ERS scatter {c.ours_over_ers.median():.3f} (16-84%: {c.ours_over_ers.quantile(0.16):.3f}-"
        f"{c.ours_over_ers.quantile(0.84):.3f}); median ours/photon {c.ours_over_photon.median():.3f}"
    )
    for a, b in ((0.85, 1.0), (1.0, 1.7), (1.7, 2.9), (0.6, 0.85)):
        s = c[(c.wave_low >= a) & (c.wave_low < b)]
        if len(s):
            print(
                f"  {a}-{b} um: n={len(s)} median ours/ERS {s.ours_over_ers.median():.3f}, ours/photon "
                f"{s.ours_over_photon.median():.3f}"
            )


if __name__ == "__main__":
    main()
