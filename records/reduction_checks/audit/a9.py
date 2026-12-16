"""Measure how the depth of each channel changes with the minimum-mu cutoff of the limb darkening.

For a subset of channels it refits the transit depth with the limb darkening computed at each cutoff and prints the mean
shift against the saved coefficients. Reuses the model and fit functions of `a4.py` by executing its source.
"""

import numpy as np, glob, pandas as pd, warnings

warnings.filterwarnings("ignore")
exec(open("a4.py").read().split("rows = []")[0])
from exotic_ld import StellarLimbDarkening

dd = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/exotic_ld_data"
sld = StellarLimbDarkening(M_H=0.13, Teff=6304, logg=4.36, ld_model="stagger", ld_data_path=dd, verbose=0)
for det in ["nrs1", "nrs2"]:
    d = R + det
    bins = np.loadtxt(d + "/bins.txt")
    ref = np.load(A + f"ld_{det}.npy")
    w = pd.read_csv(glob.glob(d + "/Stage5/*/*/S5_emcee_fitparams_white.csv")[0]).set_index("Parameter")["50th"]
    chs = range(5, len(bins) - 1, 3)
    for mu in (0.0, 0.1, 0.2, 0.3, 0.4, 0.5):
        sh = []
        us = []
        for ch in chs:
            u = np.array(sld.compute_quadratic_ld_coeffs(bins[ch] * 1e4, "JWST_NIRSpec_G395H", mu_min=mu))
            t = ascii.read(glob.glob(d + f"/Stage5/*/*/*Table_Save_ch{ch:02d}.txt")[0], format="ecsv")
            time = np.array(t["time"])
            y = np.array(t["lcdata"])
            e = np.array(t["lcerr"])
            ok = (e > 0) & (y > 0)
            p = pd.read_csv(glob.glob(d + f"/Stage5/*/*/S5_emcee_fitparams_ch{ch:02d}.csv")[0]).set_index("Parameter")[
                "50th"
            ]
            x0 = fit(time[ok], y[ok], e[ok], p["rp"], w["t0"], w["a"], w["inc"], ref[ch])
            x = fit(time[ok], y[ok], e[ok], p["rp"], w["t0"], w["a"], w["inc"], u)
            sh.append((x[0] ** 2 - x0[0] ** 2) * 1e6)
            us.append(u)
        print(
            det,
            "mu_min",
            mu,
            "mean u",
            np.mean(us, 0).round(4),
            "mean depth shift vs used (ppm)",
            np.mean(sh).round(1),
            "std",
            np.std(sh).round(1),
        )
