"""WASP-107b spectra for fit.py: the final ones, and NIRISS alone from the treatments of one visit."""

import csv

import numpy as np
import rows
import spots
from retrieval_framework import stellar

METHOD = rows.HERE.parents[1] / "reduction_checks/WASP-107b_checks/soss_bar/logs/s3_method.csv"
EDGES = rows.HERE.parents[2] / "data/inhouse_reductions/WASP-107b_SOSS/order1/bins_pub.txt"
SHIFT = -1.02e-3  # um, true minus labelled SOSS wavelength
grid = stellar.load_grid(stellar.grid_path())
teff, logg, _ = spots.HOSTS["wasp107b"]


def save(name, lo, hi, d, s, g):
    """Write one spectrum with the stellar grid's log flux in its bins."""
    lo, hi = (np.where(g == "NIRISS", x + SHIFT, x) for x in (lo, hi))
    log_s = spots.bin_log_s(grid, {"wl_lo": lo, "wl_hi": hi}, logg)
    star = {"log_s": log_s, "teff_k": grid.teff_k, "teff": teff}
    np.savez(rows.HERE / f"{name}.npz", wl_lo=lo, wl_hi=hi, depth=d, sigma=s, group=g, **star)


run = rows.load(rows.CHECKS / "newdata_final")
ok = np.isfinite(run.sig)
lo, hi = run.obs["wl_lo"], run.obs["wl_hi"]
save("all", lo[ok], hi[ok], run.d[ok], run.sig[ok], run.g[ok])

# the published spectrum's bins: our reduction, ours with free limb darkening, and the published depths
table = [r for r in csv.DictReader(METHOD.open()) if r["det"] == "order1"]
edges = np.loadtxt(EDGES)
for name, case, depth, err in (
    ("soss_ours", "B ours (443 removed)", "d", "e_prod"),
    ("soss_ldfree", "LD free (q1, q2 uniform)", "d", "e_prod"),
    ("soss_krish", "B ours (443 removed)", "d_pub", "e_pub"),
):
    r = [x for x in table if x["case"] == case]
    a, b = edges[[np.argmin(abs(edges.mean(1) - float(x["wave"]))) for x in r]].T
    keep = (a > 1.02) & (b < 2.46) & np.logical_not((a < 1.0833) & (b > 1.0833))
    d, s = (np.array([float(x[c]) for x in r]) * 1e-6 for c in (depth, err))
    save(name, a[keep], b[keep], d[keep], s[keep], np.array(["NIRISS"] * keep.sum()))

# the survey's bins, with the refits of refit.py and their own errors
z = np.load(rows.HERE / "refit.npz")
q = ok & (run.g == "NIRISS")
for name, case in (("soss_free2", "LD free"), ("soss_fix2", "LD free, one orbit, bump masked")):
    d, s = rows.refitted(run, z, list(z["cases"]).index(case), own_errors=True)
    save(name, lo[q], hi[q], d[q], s[q], run.g[q])
