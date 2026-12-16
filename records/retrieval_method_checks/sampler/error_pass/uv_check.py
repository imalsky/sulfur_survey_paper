"""Check the stellar flux and atmosphere files of each survey case.

For the flux file: wavelength monotonic, integrated flux against sigma Teff^4, flux at 121.6 and 300 nm.
For the atmosphere file: pressure, temperature and Kzz ranges. Reads data/survey/<case>/ of vulcan-retrieval.
"""

import numpy as np, glob, yaml

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/"
sig = 5.670374e-5
import csv

comp = {r["pl_name"]: r for r in csv.DictReader(open(R + "scratch/survey_decisions/hosts_params/pscomppars.csv"))}
m = {
    "w17b": "WASP-17 b",
    "wasp94ab": "WASP-94 A b",
    "ngts2b": "NGTS-2 b",
    "hatp30b": "HAT-P-30 b",
    "wasp15b": "WASP-15 b",
    "tres4b": "TrES-4 b",
}
for c, pl in m.items():
    d = np.loadtxt(R + f"data/survey/{c}/sflux_{c}_survey.txt", skiprows=1)
    wl, f = d[:, 0], d[:, 1]
    teff = float(comp[pl]["st_teff"])
    bol = np.trapz(f, wl)
    print(
        c,
        "n",
        len(wl),
        "wl %.3f-%.1f nm" % (wl.min(), wl.max()),
        "mono",
        np.all(np.diff(wl) > 0),
        "min f",
        f.min(),
        "int/sigmaT4 %.4f" % (bol / (sig * teff**4)),
        "F(121.6)",
        np.interp(121.6, wl, f),
        "F(300)",
        np.interp(300, wl, f),
    )
    a = np.loadtxt(R + f"data/survey/{c}/atm_{c}_survey.txt", skiprows=2)
    print(
        "   atm n",
        len(a),
        "P dyn %.3e-%.3e" % (a[:, 0].max(), a[:, 0].min()),
        "T %.0f-%.0f" % (a[:, 1].min(), a[:, 1].max()),
        "Kzz",
        set(a[:, 2]),
    )
