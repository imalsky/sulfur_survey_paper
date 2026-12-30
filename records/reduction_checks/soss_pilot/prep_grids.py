"""Write each published SOSS spectrum as one table per order: wave_low, wave_hig (um), depth_ppm, err_ppm.

usage: prep_grids.py
Grids:
  w39b_cm24: Carter et al. 2024 fixed-LD R100 (ERS data synthesis, Zenodo 10161743): exact edges, Rp/R* given;
             depth = (Rp/R*)^2, error = 2 Rp/R* x mean of the two Rp/R* errors (as the survey compare.py).
  w39b_f23:  Feinstein et al. 2023 (NASA archive table 5078_1): edges are centre +- BANDWIDTH (inferred
             half-width, 5-decimal rounding), depth in %; order 2 below 0.86 um, order 1 above.
  w96b_r26:  Radica et al. 2026 exoTEDRF R300 prior-LD slope (Zenodo 17065171): edges wave +- wave_err, order
             column. The survey file (vulcan-retrieval data/survey/w96b/NIRISS_SOSS_R300.csv) is checked to be its
             order-1 rows above 1.02 um.
"""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PUB = HERE / "published"
RAW = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw")
SURVEY_W96 = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/w96b/NIRISS_SOSS_R300.csv")
PPM_PER_PERCENT = 1e4
F23_ORDER_SPLIT_UM = 0.86
# ExoTiC-LD SOSS throughput ranges (um). A bin with no overlap gets no limb darkening, so it is dropped and listed.
LD_RANGE_UM = {1: (0.83, 2.81), 2: (0.63, 1.26)}


def write(name: str, lo, hi, d, e) -> None:
    """Drop bins outside the limb-darkening throughput range and write the table and bin-edge files."""
    order = int(name[-1])
    keep = (hi > LD_RANGE_UM[order][0]) & (lo < LD_RANGE_UM[order][1])
    drop = np.logical_not(keep)
    for a, b in zip(lo[drop], hi[drop]):
        print(f"{name}: dropped bin {a:.4f}-{b:.4f} um, outside the ExoTiC-LD SOSS order {order} throughput")
    lo, hi, d, e = lo[keep], hi[keep], d[keep], e[keep]
    t = pd.DataFrame({"wave_low": lo, "wave_hig": hi, "depth_ppm": d, "err_ppm": e})
    t.to_csv(PUB / f"{name}.csv", index=False)
    np.savetxt(PUB / f"{name}_bins.txt", np.column_stack([lo, hi]), fmt="%.8f")
    print(name, len(t), f"{lo.min():.4f}-{hi.max():.4f} um")


def main() -> None:
    """Convert the three published spectra to the common table format and check the survey WASP-96b file."""
    for o in (1, 2):
        t = pd.read_csv(PUB / f"cm24_fixedLD_order{o}_R100.csv")
        rp = t["rp/rs"].to_numpy()
        write(
            f"w39b_cm24_o{o}",
            t["wave_low"].to_numpy(),
            t["wave_hig"].to_numpy(),
            rp**2 * 1e6,
            2 * rp * 0.5 * (t["rp/rs_err_low"] + t["rp/rs_err_hih"]).to_numpy() * 1e6,
        )

    rows = [line.split() for line in open(RAW / "WASP-39b/WASP_39_b_3.11466_5078_1.tbl") if line[0] not in "\\|"]
    w, bw, d, ep, em = (np.array([float(r[i]) for r in rows]) for i in (0, 1, 2, 3, 4))
    for o, sel in ((1, w > F23_ORDER_SPLIT_UM), (2, w < F23_ORDER_SPLIT_UM)):
        write(
            f"w39b_f23_o{o}",
            w[sel] - bw[sel],
            w[sel] + bw[sel],
            d[sel] * PPM_PER_PERCENT,
            0.5 * (ep[sel] - em[sel]) * PPM_PER_PERCENT,
        )

    f = (
        RAW / "zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/"
        "WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv"
    )
    t = pd.read_csv(f, comment="#")
    for o in (1, 2):
        s = t[t["order"] == o].sort_values("wave")
        write(
            f"w96b_r26_o{o}",
            (s.wave - s.wave_err).to_numpy(),
            (s.wave + s.wave_err).to_numpy(),
            s.dppm.to_numpy(),
            s.dppm_err.to_numpy(),
        )
    s = t[(t["order"] == 1)].sort_values("wave")
    v = pd.read_csv(SURVEY_W96)
    m = s[np.isin(np.round(s.wave.to_numpy(), 6), np.round(v.wave.to_numpy(), 6))]
    d_rel = np.max(np.abs(m.dppm.to_numpy() - 1e6 * v["rp/rs"].to_numpy() ** 2)) if len(m) == len(v) else np.nan
    print(f"survey W96 file: {len(v)} rows, {len(m)} matched in Zenodo order 1; max |depth diff| {d_rel:.3f} ppm")


if __name__ == "__main__":
    main()
