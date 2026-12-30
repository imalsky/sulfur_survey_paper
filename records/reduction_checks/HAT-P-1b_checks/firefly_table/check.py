"""Ashtari et al. 2026 HAT-P-1b journal table (dbf2.txt): FIREFLy errors and a one-bin shift of the FIREFLy depths.

Usage: python -I check.py PAPER_DIR  (writes to stdout)
"""
import re
import sys
from pathlib import Path

import numpy as np

COLS = [(0, 5), (6, 11), (12, 17), (18, 21), (22, 25), (26, 31), (32, 35), (36, 41), (42, 45)]
NRS_SPLIT_UM = 3.8  # the NRS1/NRS2 gap
RED_UM = 4.45  # past the 30 nm bins at 4.418 and 4.448 um


def main(paper: Path) -> None:
    lines = [ln for ln in (paper / "records/published_spectra/raw/aj172_275_HAT-P-1b/dbf2.txt").read_text().splitlines()
             if re.match(r"^\d\.\d{3} ", ln)]
    a = np.array([[float(ln[i:j]) for i, j in COLS] for ln in lines])
    w, eur, eur_lo, fire, fire_err, tsw_err = a[:, 0], a[:, 2], a[:, 3], a[:, 5], a[:, 6], a[:, 8]
    for name, m in (("NRS1", w < NRS_SPLIT_UM), ("NRS2", w > NRS_SPLIT_UM)):
        print(f"{name}: {m.sum()} rows; FIREFLy error == Eureka! lower error in {(fire_err[m] == eur_lo[m]).sum()};"
              f" Tswift error == Eureka! lower error in {(tsw_err[m] == eur_lo[m]).sum()}")
    for name, m in (("NRS2 blue of 4.44 um", (w > NRS_SPLIT_UM) & (w < 4.44)), ("red of 4.45 um", w > RED_UM)):
        e, f = eur[m], fire[m]
        for s in (0, 1):
            print(f"{name}: std(FIREFLy[i+{s}] - Eureka![i]) = {np.std(f[s:] - e[:len(e) - s]):.1f} ppm")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
