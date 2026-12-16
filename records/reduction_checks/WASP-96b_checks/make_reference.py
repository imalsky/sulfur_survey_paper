"""Write the WASP-96b pass-bar reference: the paper's Eureka! R = 300 spectrum, on its own bins.

usage: make_reference.py FIGURE_CSV TABLE_NRS1_CSV TABLE_NRS2_CSV OUT_DIR
FIGURE_CSV is the Eureka! spectrum read from the paper's figure (published_reductions.py): centre (um), depth
and error (ppm). The tables are the paper's exoTEDRF spectra, which give the bin edges. A figure point takes the
edges of the table bin whose centre is nearest, times one factor per detector: the median ratio of the centres,
or 1 when that is within SAME_BIN of 1. On NRS1 the centres are the same, and on NRS2 the Eureka! bins sit 0.089 %
lower. A figure point farther than SHIFTED_BIN from every table bin is left out. Output columns are those of the
other reference files.
"""

import pathlib
import sys

import numpy as np
import pandas as pd

SAME_BIN = 1e-4  # relative difference of two centres of one bin (published_reductions.py)
SHIFTED_BIN = 1.3e-3  # largest relative distance of a figure centre from its table bin (published_reductions.py)
PPM = 1e6

figure = pd.read_csv(sys.argv[1])
out = pathlib.Path(sys.argv[4])
for det, table_file in (("NRS1", sys.argv[2]), ("NRS2", sys.argv[3])):
    table = pd.read_csv(table_file)
    centre = table["wave"].to_numpy()
    points = figure[["wave", "depth_ppm", "err_ppm"]].to_numpy()
    nearest = np.array([int(np.argmin(np.abs(centre - w))) for w in points[:, 0]])
    ratios = points[:, 0] / centre[nearest]
    inside = np.abs(ratios - 1) <= SHIFTED_BIN
    factor = float(np.median(ratios[inside]))
    factor = 1.0 if abs(factor - 1) < SAME_BIN else factor
    rows = []
    for (wave, depth, err), k in zip(points[inside], nearest[inside]):
        rp = np.sqrt(depth / PPM)
        rp_err = err / PPM / (2 * rp)
        rows.append((wave, table["wave_low"][k] * factor, table["wave_hig"][k] * factor, rp, rp_err, rp_err))
    made = pd.DataFrame(rows, columns=["wave", "wave_low", "wave_hig", "rp/rs", "rp/rs_err_low", "rp/rs_err_hih"])
    made.to_csv(out / f"G395H_{det}_R300_eureka_from_figure.csv")
    print(
        f"{det}: {len(made)} of {len(table)} table bins have a figure point; edges times {factor:.6f}; "
        f"bins overlap: {bool(np.any(made['wave_low'].to_numpy()[1:] < made['wave_hig'].to_numpy()[:-1] - 1e-6))}"
    )
