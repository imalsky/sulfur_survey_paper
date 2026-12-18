"""Clean print of the step chain (exp6_chain.csv) and the published reductions against each other."""

import h5py, numpy as np, pandas as pd
import lcfit as L

c = pd.read_csv("exp6_chain.csv")
e1 = pd.read_csv("exp1_split.csv")
epub = e1.epub.to_numpy()
B = range(7)
print("part".ljust(44) + "".join(f"{e1.wave[i]:>11.3f}" for i in B) + "   wmean")
for _, r in c.iterrows():
    s = np.array([r[f"b{i}_ppm"] for i in range(20)])
    print(
        r.part[:44].ljust(44)
        + "".join(f"{s[i]:+5.0f}/{(s[i] - r.wmean) / epub[i]:+.2f}".rjust(11) for i in B)
        + f"   {r.wmean:+.0f}"
    )
Z = L.Z + "Figure2_Spectra/spectra/"
sp = {}
for n, key in (
    ("Eureka!-wasp-39b-spectrum.h5", "E"),
    ("SPARTA-wasp39b-spectrum.h5", "S"),
    ("Tiberius-wasp-39b-spectrum.h5", "T"),
):
    with h5py.File(Z + n) as h:
        sp[key] = (h["wavelength"][()], h["dppm"][()], h["dppm_error"][()])
for k, (wv, dd, ee) in sp.items():
    print(k, np.round(wv[:8], 3), np.round(dd[:8]), np.round(ee[:8]))
E, S, T = sp["E"], sp["S"], sp["T"]


def pair(a, b, na, nb):
    """Print the weighted offset and blue-bin differences between spectra a and b."""
    idx = [int(np.argmin(np.abs(b[0] - x))) for x in a[0]]
    ok = np.abs(b[0][idx] - a[0]) < 0.01
    m = ok & (a[0] < 10)
    da = a[1][m] - b[1][idx][m]
    sg = np.hypot(a[2][m], b[2][idx][m])
    off = np.sum(da / sg**2) / np.sum(1 / sg**2)
    print(
        f"{na}-{nb}: {m.sum()} common bins <10um, offset {off:+.0f} ppm; blue (5-6.5um) diffs ppm:",
        np.round(da[:6]),
        "post-offset/sigma:",
        np.round((da[:6] - off) / sg[:6], 2),
        "median |post| all:",
        np.round(np.median(np.abs((da - off) / sg)), 2),
    )


pair(E, S, "Eureka", "SPARTA")
pair(E, T, "Eureka", "Tiberius")
pair(S, T, "SPARTA", "Tiberius")
