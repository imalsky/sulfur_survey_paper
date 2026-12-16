"""List survey-spectrum bins that stand out from their neighbours, and print the first and last bins of some spectra.

A bin is listed when its depth differs by more than 5 of its own sigma from the median of its six nearest neighbours.
Reads data/survey/<case>/*.csv of vulcan-retrieval.
"""

import numpy as np, glob, os

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/"
for c in ["w17b", "wasp94ab", "ngts2b", "hatp30b", "wasp15b", "tres4b"]:
    for f in sorted(glob.glob(R + c + "/*.csv")):
        d = np.loadtxt(f, delimiter=",", skiprows=1)
        wl = d[:, 1]
        dep = d[:, 4] ** 2
        err = 2 * d[:, 4] * d[:, 5]
        # local outlier score: vs median of 4 nearest neighbours (excluding self),
        # in sigma of own error combined with neighbour scatter
        out = []
        for i in range(len(wl)):
            nb = [j for j in range(max(0, i - 3), min(len(wl), i + 4)) if j != i]
            m = np.median(dep[nb])
            s = np.sqrt(err[i] ** 2 + (1.4826 * np.median(np.abs(dep[nb] - m))) ** 2 if len(nb) > 2 else err[i] ** 2)
            out.append((dep[i] - m) / err[i])
        out = np.array(out)
        bad = np.where(np.abs(out) > 5)[0]
        print(
            os.path.basename(f).ljust(30),
            c,
            "n",
            len(wl),
            "bins |dev|>5 sigma_own vs 6 nearest neighbours:",
            [
                (
                    round(wl[i], 4),
                    round(out[i], 1),
                    round(
                        (dep[i] - np.median(dep[[j for j in range(max(0, i - 3), min(len(wl), i + 4)) if j != i]]))
                        * 1e6
                    ),
                )
                for i in bad
            ],
        )
d = np.loadtxt(R + "w17b/G395H_NRS1_R100.csv", delimiter=",", skiprows=1)
print(
    "w17b NRS1 first 4 bins: wl, depth, err ppm:",
    [(round(a, 4), round(b**2, 6), round(2 * b * c * 1e6)) for a, b, c in zip(d[:4, 1], d[:4, 4], d[:4, 5])],
)
n = np.loadtxt(R + "w17b/NIRISS_SOSS_O1_R100.csv", delimiter=",", skiprows=1)
print(
    "w17b NIRISS last 4 bins:",
    [(round(a, 4), round(b**2, 6), round(2 * b * c * 1e6)) for a, b, c in zip(n[-4:, 1], n[-4:, 4], n[-4:, 5])],
)
n = np.loadtxt(R + "wasp94ab/NIRISS_SOSS.csv", delimiter=",", skiprows=1)
print("94Ab NIRISS last 3:", [(round(a, 4), round(b**2, 6)) for a, b in zip(n[-3:, 1], n[-3:, 4])])
d = np.loadtxt(R + "wasp94ab/G395H_NRS1_R100.csv", delimiter=",", skiprows=1)
print("94Ab NRS1 first 3:", [(round(a, 4), round(b**2, 6)) for a, b in zip(d[:3, 1], d[:3, 4])])
