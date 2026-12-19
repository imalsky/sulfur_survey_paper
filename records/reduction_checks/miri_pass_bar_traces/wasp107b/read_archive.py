"""Read the three Dyrek et al. 2024 archive tables (Extended Data Table 1: Eureka!, CASCADe, TEATRO) and the Welbanks
et al. 2024 MIRI spectrum; write refs_dyrek_three.csv and refs_welbanks.csv. Run with python -I (untrusted input):
it imports nothing from this folder.

usage: python -I read_archive.py ARCHIVE_DIR WELBANKS_SPECTRUM OUT_DIR
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

arch, welb, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])


def tbl(path: Path) -> pd.DataFrame:
    lines = [ln for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("\\")]
    head = [h.strip() for h in lines[0].strip("|").split("|")]
    rows = [[c.strip() for c in ln.strip().strip("|").split("|")] if ln.startswith("|") else ln.split()
            for ln in lines[4:]]
    df = pd.DataFrame([r[: len(head)] for r in rows], columns=head)
    return df


cols = {}
for name, f in (("eureka", "WASP_107_b_3.12045_5285_1.tbl"), ("cascade", "WASP_107_b_3.12045_5285_2.tbl"),
                ("teatro", "WASP_107_b_3.12045_5285_3.tbl")):
    df = tbl(arch / f)
    w = df["CENTRALWAVELNG"].astype(float).to_numpy()
    cols["wave"] = w
    cols[f"{name}_ppm"] = df["PL_TRANDEP"].astype(float).to_numpy() * 1e4
    cols[f"{name}_err_ppm"] = 0.5 * (df["PL_TRANDEPERR1"].astype(float).abs()
                                     + df["PL_TRANDEPERR2"].astype(float).abs()).to_numpy() * 1e4
d = pd.DataFrame(cols)
d.to_csv(out / "refs_dyrek_three.csv", index=False, float_format="%.6g")
print(d.head(6).to_string())
w = np.loadtxt(welb)
pd.DataFrame({"wave": w[:, 0], "half_width": w[:, 1], "depth_ppm": w[:, 2] * 1e6, "err_ppm": w[:, 3] * 1e6}).to_csv(
    out / "refs_welbanks.csv", index=False, float_format="%.6g")
print(len(d), "Dyrek rows;", len(w), "Welbanks rows")
