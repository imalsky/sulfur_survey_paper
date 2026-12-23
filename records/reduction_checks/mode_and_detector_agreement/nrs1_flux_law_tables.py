"""Write the change of a run's NRS1 depths under the line of ramp_halves_and_flux.py, for shift.py to reweight.

Usage, from the vulcan-retrieval root with JAX_PLATFORMS=cpu: python <this file> PLANET VISIT K OUT.csv, with PLANET as
hatp1b, VISIT its folder in data/inhouse_reductions and K the part of the line that is added (1: depth at low signal).
The weighted mean is taken out, because the fit has a free offset per detector.
"""

import csv
import sys
from argparse import Namespace
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, "scratch/survey_checks")
import spotcube

LAW_PER_FLUX = 0.012  # fraction of the depth per 1e5 electrons per column and integration
FINAL = {"wasp96b", "toi1130b"}  # runs named _final, the others _full
OURS = Path(__file__).resolve().parents[3] / "data/inhouse_reductions"

planet, visit, part, out = sys.argv[1:]
name = planet + ("_final" if planet in FINAL else "_full")
run, _ = spotcube.load(name, Namespace(data=None, add=[], soss=False))
use = run.g == "NRS1"
low, high = run.obs["wl_lo"][use], run.obs["wl_hi"][use]
with h5py.File(next((OURS / visit / "nrs1").glob("Stage3/*/*/S3_*_SpecData.h5"))) as file:
    wave, column = file["wave_1d"][:], np.nanmedian(file["optspec"][:], axis=0) / 1e5
flux = np.array([np.nanmedian(column[(wave >= a) & (wave < b)]) for a, b in zip(low, high, strict=True)])
change = float(part) * LAW_PER_FLUX * flux * run.d[use] * 1e6
change -= np.average(change, weights=run.sig[use] ** -2)
print(f"{planet}: NRS1 flux {flux.min():.2f}-{flux.max():.2f}, change {change.min():+.0f} to {change.max():+.0f} ppm,")
print(f"  rms {change.std():.0f}, median error {np.median(run.sig[use]) * 1e6:.0f}")
with open(out, "w") as file:
    table = csv.writer(file)
    table.writerow(["group", "wl_lo", "wl_hi", "dppm", "escale"])
    table.writerows(["NRS1", a, b, x, 1.0] for a, b, x in zip(low.tolist(), high.tolist(), change, strict=True))
