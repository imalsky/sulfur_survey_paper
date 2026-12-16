"""Compare the planet and star numbers in each survey run spec with values recomputed from the archive tables.

Recomputes stellar radius, planet radius (from the median depth), gravity, equilibrium and irradiation temperatures and
the mass uncertainty, and prints them beside the values in runs/survey/<case>.yaml of vulcan-retrieval.
"""

import numpy as np, yaml, glob, csv, html, re

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/"
H = R + "scratch/survey_decisions/hosts_params/"
RSUN, MJUP, AU, G = 6.957e10, 1.89813e30, 1.495978707e13, 6.6743e-8
comp = {r["pl_name"]: r for r in csv.DictReader(open(H + "pscomppars.csv"))}
mass = {r["pl_name"]: r for r in csv.DictReader(open(H + "mass_most_precise.csv"))}
ars = {r["pl_name"]: r for r in csv.DictReader(open(H + "ars/ars_most_precise.csv"))}
cases = {
    "wasp17b_all": ("WASP-17 b", "w17b"),
    "wasp17b_patchy": ("WASP-17 b", "w17b"),
    "wasp94ab_all": ("WASP-94 A b", "wasp94ab"),
    "ngts2b_all": ("NGTS-2 b", "ngts2b"),
    "hatp30b_all": ("HAT-P-30 b", "hatp30b"),
    "wasp15b_all": ("WASP-15 b", "wasp15b"),
    "tres4b_all": ("TrES-4 b", "tres4b"),
}
for stem, (pl, case) in cases.items():
    s = yaml.safe_load(open(R + f"runs/survey/{stem}.yaml"))["config"]
    c = comp[pl]
    rstar = float(c["st_rad"]) * RSUN
    teff = float(c["st_teff"])
    a = float(ars[pl]["ratdor"])
    mp = float(mass[pl]["mass_mjup"]) * MJUP
    teq = teff / np.sqrt(2 * a)
    deps = []
    for g, fl in s["obs_products"].items():
        for f in fl:
            d = np.loadtxt(R + s["obs_dir"] + "/" + f, delimiter=",", skiprows=1)
            deps += list(d[:, 4] ** 2)
    rp = np.sqrt(np.median(deps)) * rstar
    g = G * mp / s["rp_cm"] ** 2
    print(
        stem,
        "rstar %.6e vs %.6e" % (rstar, s["rstar_cm"]),
        "rp %.6e vs %.6e" % (rp, s["rp_cm"]),
        "g %.2f vs %.2f" % (g, s["tp_gravity_cgs"]),
        "Teq %.1f -> Tirr %.1f %.1f vs" % (teq, 0.4 * np.sqrt(2) * teq, 1.4 * np.sqrt(2) * teq),
        s["prior_Tirr"],
        "lnM_sigma %.4f vs %.4f" % (float(mass[pl]["frac_err"]), s["prior_lnM_sigma"]),
        "nbins",
        len(deps),
    )
    print("   c_o hi C/O", None)
