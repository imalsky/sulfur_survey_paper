"""The SO2 shape fitted to published spectra by themselves: planets that should have none against planets that may.  Straight line, CO2 and SO2 shapes over 3.84-4.45 um, quoted errors."""

from pathlib import Path

import numpy as np

H = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/excess")
RAW = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw")
f, g = np.load(H / "out/hatp26b.npz"), np.load(H / "gone_all/hatp26b.npz")
o = np.load(H.parents[1] / "output/survey/hatp26b_all_nautilus/observations.npz")
wl = o["wl"]
so2 = np.nanmean(f["mu"][g["use"]] - g["SO2"], 0)
gases = list(f["gases"].astype(str))
co2 = np.nanmedian(f["add"], 0)[gases.index("CO2"), 5]
k = np.argsort(wl)
shape = lambda x, t: np.interp(x, wl[k], t[k]) / t[(wl > 3.85) & (wl < 4.45)].max()


def fit(x, d, e):
    q = (x > 3.84) & (x < 4.45) & np.isfinite(d) & (e > 0)
    x, d, e = x[q], d[q], e[q]
    out = []
    for with_co2 in (True, False):
        a = np.array([np.ones_like(x), x - 4.1, shape(x, so2), *([shape(x, co2)] if with_co2 else [])]).T
        c = np.linalg.inv((a / e[:, None] ** 2).T @ a)
        p = c @ (a.T @ (d / e**2))
        chi = (((d - a @ p) / e) ** 2).sum() / (x.size - a.shape[1])
        out += [p[2], c[2, 2] ** 0.5, chi]
    return *out, np.median(d)


rows = []
for p in ("KELT-7b", "WASP-17b", "WASP-94Ab", "TrES-4b", "NGTS-2b", "HAT-P-30b", "WASP-15b"):
    for code in ("Eureka", "Tiberius"):
        t = np.loadtxt(RAW / f"zenodo_23244472/transmission_spectra/{p}_{code}_R400_nrs2.txt")
        rows.append((p, code, *fit(t[:, 0], t[:, 2] * 1e6, t[:, 3] * 1e6)))
for v in (1, 2):
    t = np.loadtxt(RAW / f"zenodo_13363863_L98-59c_G395H/vis{v}_eureka_spectrum.csv", delimiter=",")
    rows.append(("L98-59c", f"visit {v}", *fit(t[:, 0], t[:, 1] * 1e6, t[:, 2] * 1e6)))
t = np.loadtxt(next((RAW / "zenodo_10572758_GJ341b_NIRCam").rglob("GJ341b_Eureka_spectrum.txt")))
rows.append(("GJ341b", "NIRCam", *fit(t[:, 0], t[:, 2], t[:, 3])))
for q in rows:
    print(
        f"{q[0]:10s} {q[1]:9s} SO2 shape {q[2]:5.0f} +- {q[3]:3.0f} ppm (chi2 {q[4]:.2f}); without a CO2 term {q[5]:5.0f} +- {q[6]:3.0f} ({q[7]:.2f}); depth {q[8]:6.0f} ppm, share of it {q[2] / q[8] * 100:5.2f} +- {q[3] / q[8] * 100:4.2f} %"
    )
