"""Change of each MIRI depth when the blank skies drop the first group too (usage: compare_excess.py KEPT.npz DROPPED.npz).

The sky light under the trace is the side columns' level times the summed excess of the aperture's columns. Taken from a
spectrum that holds the star, it changes a depth by the depth times that light over the star. Run with the Eureka! Python
`-E -s`; writes compare_excess.csv beside this file, in ppm, per 1 um band.
"""

import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
from miri_sky import sky_excess  # noqa: E402

VISITS = {  # groups an integration, Rp/R* (targets.toml)
    "WASP-39b": (100, 0.146),
    "HAT-P-12b": (150, 0.137),
    "WASP-107b": (40, 0.143),
    "WASP-80b": (29, 0.171),
    "HD209458b": (7, 0.121),
}
HALF_WIDTH, BACKGROUND_HALF_WIDTH = 5, 11
rows = []
for planet, (groups, rp) in VISITS.items():
    run = sorted((PAPER / f"data/inhouse_reductions/{planet}_MIRI_LRS/mirimage/Stage3").glob("S3_*/*/S3_*SpecData.h5"))[-1]
    with h5py.File(run) as h:
        x, y, wave = h["x"][:], h["y"][:], h["wave_1d"][:]
        sky = np.nanmedian(h["skylev"][:], axis=0)
        star = np.nanmedian(h["stdspec"][:], axis=0)
        source = int(np.argmax(np.nansum(h["medflux"][:], axis=1)))
    light = []
    for blanks in sys.argv[1:3]:
        c = sky_excess(groups, x.astype(int), y.astype(int), source, BACKGROUND_HALF_WIDTH, Path(blanks)).correction
        light.append(c[source - HALF_WIDTH : source + HALF_WIDTH + 1].sum(axis=0))
    with np.load(run.parent / "S3_miri_sky_excess.npz") as f:
        same = np.nanmax(np.abs(f["correction"] - sky_excess(groups, x.astype(int), y.astype(int), source,
                                                              BACKGROUND_HALF_WIDTH, Path(sys.argv[1])).correction))  # fmt: skip
    row = {"planet": planet, "groups": groups, "kept_map_against_saved": same}
    for lo in range(5, 10):
        band = (wave >= lo) & (wave < lo + 1)
        kept, dropped = (float(np.nanmedian((s * sky / star)[band])) * rp**2 * 1e6 for s in light)
        row |= {f"{lo}-{lo + 1} kept": round(kept, 1), f"{lo}-{lo + 1} change": round(dropped - kept, 1)}
    rows.append(row)
table = pd.DataFrame(rows)
table.to_csv(HERE / "compare_excess.csv", index=False)
print(table.to_string(index=False))
