"""Per-bin tables of the emcee runs against each reference (group_bar's _plot output), and the current-map screen.

usage: python -I perbin.py   (writes perbin.csv and map_alt.log)
The current-map screen is records/reduction_checks/miri_pass_bar_traces/h12_map_alt.py's: the CASCADe archive table
(centres 5.1, 5.3, ... um) interpolated linearly to the centres of our bins, as if CASCADe binned x.0-x.2 um on
our map; a screen, not a re-binning.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_miri_why")
sys.path.insert(0, str(HERE))
import mcmc_stats  # noqa: E402
from bar_screen import bar  # noqa: E402

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
rows = []
for top, nkept, refs in mcmc_stats.RUNS:
    for name, ref in refs:
        try:
            g = mcmc_stats.compare.group_bar(top, "mirimage", str(ref), 50, nkept, [5.0, 10.0])
        except (ValueError, FileNotFoundError, KeyError) as e:
            print(f"{top.name} vs {name}: skipped ({e})")
            continue
        wave, d_pub, e_pub, d_ours, e_ours, resid = g["_plot"]
        rows.append(
            pd.DataFrame(
                {
                    "ours": top.name,
                    "reference": name,
                    "wave": wave,
                    "d_pub_ppm": d_pub * 1e6,
                    "e_pub_ppm": e_pub * 1e6,
                    "d_ours_minus_offset_ppm": d_ours * 1e6,
                    "e_ours_ppm": e_ours * 1e6,
                    "offset_ppm": g["offset_ppm"],
                    "resid_sigma": resid,
                }
            )
        )
t = pd.concat(rows)
t.to_csv(HERE / "perbin.csv", index=False)

tbl = [
    ln.split()[:5]
    for ln in open(W + "records/published_spectra/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_1.tbl")
    if ln.strip() and ln[0] not in "\\|"
]
pub = np.array([[float(r[0]), float(r[2]) * 1e4, float(r[3]) * 1e4] for r in tbl])
with open(HERE / "map_alt.log", "w") as log:
    for v in ("HAT-P-12b_MIRI_LRS", "M_t200_lin"):
        g = t[(t.ours == v) & (t.reference == "CASCADe")]
        x = g.wave.to_numpy()
        d_o = (g.d_ours_minus_offset_ppm.to_numpy() + g.offset_ppm.to_numpy()) / 1e6  # fractions, as bar() takes
        e_o = g.e_ours_ppm.to_numpy() / 1e6
        dpin, epin = g.d_pub_ppm.to_numpy() / 1e6, g.e_pub_ppm.to_numpy() / 1e6
        dp, ep = np.interp(x, pub[:, 0], pub[:, 1]) / 1e6, np.interp(x, pub[:, 0], pub[:, 2]) / 1e6
        for label, (rd, re_) in (("pinned 0006", (dpin, epin)), ("current map", (dp, ep))):
            b = bar(d_o, e_o, rd, re_, x)
            r = (d_o - b["offset_ppm"] / 1e6 - rd) / np.hypot(e_o, re_)
            line = (
                f"{v:20s} {label}: offset {b['offset_ppm']:.1f}, median {b['median_abs_resid_sigma']:.3f}, "
                f"f2 {b['fraction_beyond_2sigma']:.2f}, slope {b['slope_ppm_per_um']:.1f} "
                f"({b['slope_over_scaled_err']:.2f} sigma); beyond 2: "
                f"{[f'{a:.3f}:{c:+.2f}' for a, c in zip(x, r) if abs(c) > 2]}"
            )
            print(line)
            log.write(line + "\n")
