"""Print the coverage of the 68.3 % interval, the pull's rms and the stated error against the diagonal's.

    python table.py DIR GROUP [matrix ...]
"""
import glob
import sys

import numpy as np

folder, group, want = sys.argv[1], sys.argv[2], sys.argv[3:]
for f in sorted(glob.glob(f"{folder}/{group}_*.npz")):
    z = np.load(f)
    rec, names, mats = z["rec"], z["names"], [str(m) for m in z["mats"]]
    print(f"\n{f.split('/')[-1]} ({len(rec)} visits); per template: coverage % / rms pull / stated error ppm / actual scatter ppm")
    print(" " * 16 + "chi2  " + "".join(f"{n:>25s}" for n in names) + "   with a free slope: " + " ".join(names[1:]))
    for k, m in enumerate(mats):
        if want and m not in want:
            continue
        p = rec[:, :, :, k, 0] / rec[:, :, :, k, 1]
        cells = [f"{100 * np.mean(abs(p[:, j, 0]) < 1):6.0f} {np.sqrt(np.mean(p[:, j, 0] ** 2)):5.2f} {np.median(rec[:, j, 0, k, 1]):5.1f} {np.std(rec[:, j, 0, k, 0]):5.1f} " for j in range(len(names))]
        more = " ".join(f"{100 * np.mean(abs(p[:, j, 1]) < 1):4.0f}" for j in range(1, len(names)))
        c = f"{z['chi2'][:, k].mean():5.2f} " if "chi2" in z.files else "      "
        print(f"{m:16s}{c}" + "".join(cells) + "  " + more)
