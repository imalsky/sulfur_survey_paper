"""Check each survey spectrum file for the six survey cases.

Prints, per file: bin count, wavelength and edge range, monotonic wavelengths, touching bin edges, resolving power,
Rp/Rs range, median depth error, symmetric errors, NaNs and non-positive errors.
Reads data/survey/<case>/*.csv of vulcan-retrieval.
"""

import numpy as np, glob, os

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/"
for c in ["w17b", "wasp94ab", "ngts2b", "hatp30b", "wasp15b", "tres4b"]:
    print("=====", c)
    for f in sorted(glob.glob(R + f"data/survey/{c}/*.csv")):
        d = np.loadtxt(f, delimiter=",", skiprows=1)
        wl, lo, hi, r, e1, e2 = d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5], d[:, 6]
        w = hi - lo
        R_ = wl / w
        print(
            os.path.basename(f),
            len(d),
            "wl %.4f-%.4f" % (wl.min(), wl.max()),
            "edges %.4f-%.4f" % (lo.min(), hi.max()),
            "mono",
            np.all(np.diff(wl) > 0),
            "touch",
            np.allclose(lo[1:], hi[:-1], atol=2e-6),
            "R med %.1f" % np.median(R_),
            "R range %.0f-%.0f" % (R_.min(), R_.max()),
            "rp/rs %.4f-%.4f" % (r.min(), r.max()),
            "err ppm(depth) med %.0f" % np.median(2 * r * e1 * 1e6),
            "errsym",
            np.allclose(e1, e2),
            "nan",
            np.isnan(d).any(),
            "neg",
            (e1 <= 0).any(),
        )
