"""HAT-P-1b NRS2: depths from a Stage 3 SpecData binned here onto the pub grid (box = stdspec, or optimal = optspec),
fitted as hp1_fit.py (our orbit, production Stage 4 LD fixed, c0 + c1), slope against the three published spectra
with the production bar errors held.

usage: hp1_box.py LABEL SPECDATA {box,opt} {mask,nomask}   (appends to logs/hp1_fits.csv, writes logs/hp1_depths_<LABEL>.csv)
"""

import glob
import re
import sys

import h5py
import numpy as np
import pandas as pd

sys.path.insert(
    0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/HAT-P-1b_checks/nrs2_slope"
)
import fitlib as fl  # noqa: E402

OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nirspec_slopes/logs"
label, path, kind, masking = sys.argv[1:5]
lc = fl.load()  # production light curves: times and Stage 4 LD
prod = fl.production()
edges = np.loadtxt(f"{fl.TOP}/nrs2/bins_pub.txt")
ecf = open(glob.glob(f"{fl.TOP}/ecf/nrs2/s4_pub/*.ecf")[0]).read()
masked = {int(c) for c in re.findall(r"\d+", re.search(r"^mask_columns\s+\[(.*?)\]", ecf, re.M).group(1))}
h = h5py.File(path, "r")
wave, x, t = h["wave_1d"][:], h["x"][:].astype(int), h["time"][:]
if kind == "box":
    spec, var = h["stdspec"][:], h["stdvar"][:]
    bad = ~np.isfinite(spec)
else:
    spec, var = h["optspec"][:], h["opterr"][:] ** 2
    bad = h["optmask"][:].astype(bool) | ~np.isfinite(spec)
h.close()
assert len(t) == len(lc["t"]) and np.allclose(t, lc["t"]), "times differ from production"
colok = np.array([c not in masked for c in x]) if masking == "mask" else np.ones(len(x), bool)
flux = np.full((len(edges), len(t)), np.nan)
err = np.full_like(flux, np.nan)
for i, (lo, hi) in enumerate(edges):
    sel = (wave >= lo) & (wave < hi) & colok
    good = sel[None, :] & ~bad
    flux[i] = np.where(good, spec, 0).sum(1)
    err[i] = np.sqrt(np.where(good, var, 0).sum(1))
L = dict(lc, flux=flux, err=err)
d = np.array([fl.Fitter(L, ch, lc["ld_quad"][ch]).fit()["rp"] ** 2 * 1e6 for ch in range(len(edges))])
w = prod.wave.to_numpy()
pd.DataFrame({"wave": w, "depth": d, "err_prod": prod.e}).to_csv(f"{OUT}/hp1_depths_{label}.csv", index=False)
row = {"label": label, "file": f"{path} {kind} {masking}"}
for col in ("EurTD", "FireTD", "TswTD"):
    _, dp, ep = fl.reference("NRS2", col)
    s = fl.bar_slope(w, d, prod.e.to_numpy(), dp, ep)
    row[f"slope_{col}"], row[f"err_{col}"], row[f"nsig_{col}"] = s["slope"], s["slope_err_scaled"], s["n_sigma"]
print(f"{label}: vs Eureka! {row['slope_EurTD']:+.1f} +- {row['err_EurTD']:.1f} ({row['nsig_EurTD']:.2f}); "
      f"vs FIREFLy {row['slope_FireTD']:+.1f}; vs Tswift {row['slope_TswTD']:+.1f}")
f = f"{OUT}/hp1_fits.csv"
old = pd.read_csv(f)
pd.concat([old[old.label != label], pd.DataFrame([row])]).to_csv(f, index=False)
