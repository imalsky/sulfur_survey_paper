"""Scan the start cut (linear baseline, their orbit and limb darkening) on our light curves and on the record's,
and apply the bar against each leaf: which cut does each leaf column correspond to?

usage: python cut_scan.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

from bins_and_leaves import NBIN, RAW, bar
from lsq import THEIR_ORB, load, run

HERE = Path(__file__).resolve().parent
CUTS = (2000, 4000, 6000, 8000, 9000, 10000, 11000, 12000, 14000)


def main() -> None:
    o, th, _ = load()
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    wave = pd.read_csv(HERE / "lsq_bins.csv")["wave_um"].to_numpy()
    rows = []
    for label, data in (("ours", o), ("theirs", th)):
        for cut in CUTS:
            r = run(data, THEIR_ORB, th["ld"], cut)
            d, e = r["depth"].to_numpy(), r["err"].to_numpy()
            row = {"data": label, "cut": cut}
            for k in range(4):
                b = bar(d, e, leaves[:, 1 + 2 * k], leaves[:, 2 + 2 * k], wave)
                row[f"leaf{k + 1}_median"] = b["median"]
                row[f"leaf{k + 1}_rms_ppm"] = np.std(d - leaves[:, 1 + 2 * k]) * 1e6
                row[f"leaf{k + 1}_frac2"] = b["frac2"]
                row[f"leaf{k + 1}_slope_sig"] = b["slope_sig"]
            rows.append(row)
            print(
                label,
                cut,
                " ".join(
                    f"L{k + 1} {row[f'leaf{k + 1}_median']:.3f}/{row[f'leaf{k + 1}_rms_ppm']:.1f}" for k in range(4)
                ),
                flush=True,
            )
    pd.DataFrame(rows).to_csv(HERE / "cut_scan.csv", index=False, float_format="%.4g")


if __name__ == "__main__":
    main()
