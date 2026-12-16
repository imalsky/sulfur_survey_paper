"""Write the TOI-1130b pass-bar reference: the published table with its errors times the paper's own inflation.

usage: make_reference.py PUBLISHED_NRS1_CSV PUBLISHED_NRS2_CSV OUT_DIR
Barat et al. 2026 (arXiv 2605.02036) report a reduced chi-square of 1.9 for their retrieval on the tabulated
errors and 1.01 once an error-inflation term is fitted, so that term is near sqrt(1.9) (jitter_bar.py).
"""

import pathlib
import sys

import numpy as np
import pandas as pd

PUBLISHED_REDUCED_CHI2 = 1.9
out = pathlib.Path(sys.argv[3])
for det, file in (("NRS1", sys.argv[1]), ("NRS2", sys.argv[2])):
    table = pd.read_csv(file, index_col=0)
    for column in ("rp/rs_err_low", "rp/rs_err_hih"):
        table[column] *= np.sqrt(PUBLISHED_REDUCED_CHI2)
    table.to_csv(out / f"G395H_{det}_errors_inflated.csv")
    print(f"{det}: {len(table)} bins, errors times {np.sqrt(PUBLISHED_REDUCED_CHI2):.3f}")
