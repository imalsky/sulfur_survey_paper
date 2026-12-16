"""Print the depth step across each instrument boundary of the WASP-17b and WASP-94Ab survey spectra.

The step is the error-weighted mean of the first 5 bins of the redder instrument minus that of the last 5 bins of the
bluer one, in ppm. Reads data/survey/<case>/*.csv of vulcan-retrieval.
"""

import numpy as np

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/"


def ld(c, f):
    """Return wavelength, depth and depth error of one survey csv file."""
    d = np.loadtxt(R + f"{c}/{f}", delimiter=",", skiprows=1)
    return d[:, 1], d[:, 4] ** 2, 2 * d[:, 4] * d[:, 5]


for c, ins in [
    ("w17b", ["NIRISS_SOSS_O1_R100.csv", "G395H_NRS1_R100.csv", "G395H_NRS2_R100.csv", "MIRI_LRS_ExoTiC-MIRI.csv"]),
    ("wasp94ab", ["NIRISS_SOSS.csv", "G395H_NRS1_R100.csv", "G395H_NRS2_R100.csv"]),
]:
    D = [ld(c, f) for f in ins]
    for a, b, n in zip(D[:-1], D[1:], ins[1:]):
        # mean of last 5 of a vs first 5 of b (blue->red)
        ma = np.average(a[1][-5:], weights=1 / a[2][-5:] ** 2)
        mb = np.average(b[1][:5], weights=1 / b[2][:5] ** 2)
        print(
            c,
            "boundary into",
            n,
            "depth diff (red - blue) ppm: %.0f" % ((mb - ma) * 1e6),
            "(wl %.2f -> %.2f)" % (a[0][-1], b[0][0]),
        )
