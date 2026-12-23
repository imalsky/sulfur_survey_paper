"""Collect the blank-sky rate images into data/miri_blank_skies/ (usage: build_blank_skies.py FOLDER_OF_NPZ).

The images are red.py's (first_group_dropped/): Stage 1 with the survey's MIRI settings and the flat reference. Left
out: exposures with a star in the trace (the KELT-8 background visits 5687), and those with a star beside it.
Those are ramps of MIN_GROUPS or more whose left and right side columns differ, in some 1 um band, by
MAX_SIDE_DIFFERENCE more or less than is usual. Shorter ramps drift away from the usual as the detector settles, so the test says nothing there.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "data" / "miri_blank_skies"
STAR_IN_TRACE = ("jw05687",)
MIN_GROUPS = 80
MAX_SIDE_DIFFERENCE = 0.01
LEFT, RIGHT = slice(11, 25), slice(48, 60)  # detector columns of Stage 3's background
gain = fits.getdata("/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_gain_0042.fits")
listed = pd.read_csv(HERE / "check" / "lrs.csv").set_index("fileSetName")
names = [n for n in (HERE / "check" / "blanks.txt").read_text().split() if not n.startswith(STAR_IN_TRACE)]
images, rows, differences = [], [], []
for name in names:
    with np.load(next(Path(sys.argv[1]).glob(f"{name}*.npz"))) as z:
        cut = gain[528 : 528 + 416, :72] if gain.shape[0] > 416 else gain
        image, wave = z["mean"] * cut / z["flat"], z["wl"][:, 36]
        rows.append((name, int(z["ngroups"]), int(z["nints"]), *listed.loc[name, ["date_beg", "program"]]))
    images.append(image.astype(np.float32))
    bands = [image[(wave >= um) & (wave < um + 1)] for um in range(5, 10)]
    left, right = ([np.nanmedian(np.nanmedian(b[:, side], axis=0)) for b in bands] for side in (LEFT, RIGHT))
    differences.append(2 * np.subtract(left, right) / np.add(left, right))
table = pd.DataFrame(rows, columns=["name", "n_groups", "n_integrations", "date", "program"])
table["date"] = table["date"].str[:10]
long = (table["n_groups"] >= MIN_GROUPS).to_numpy()
own = np.array(differences) - np.median(np.array(differences)[long], axis=0)
worst = own[np.arange(len(own)), np.abs(own).argmax(axis=1)]
table["side_difference_percent"] = np.round(100 * worst, 2)
table["used"] = used = np.logical_not(long & (np.abs(worst) > MAX_SIDE_DIFFERENCE))
np.savez_compressed(
    OUT / "blank_skies.npz",
    sky=np.array(images)[used],
    n_groups=table["n_groups"][used],
    name=np.array(names)[used],
)
table.sort_values("n_groups").to_csv(OUT / "blank_skies.csv", index=False)
print(table.sort_values("n_groups").to_string(index=False))
