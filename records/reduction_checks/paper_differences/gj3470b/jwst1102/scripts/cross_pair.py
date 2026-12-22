"""Paired change of each arm between two Stage 1 caches (TAG_B minus TAG_A, same arm, same binning): slope of the
depth change and its moving-block bootstrap error (fit3.paired_boot).
usage: cross_pair.py TAG_A TAG_B"""
import glob
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/gj3470b_e2e/scripts")
import fit3  # noqa: E402

F = fit3.F
ta, tb = sys.argv[1], sys.argv[2]
za = [np.load(f) for f in sorted(glob.glob(str(fit3.ITEM / "spectra" / ta / "seg*.npz")))]
zb = [np.load(f) for f in sorted(glob.glob(str(fit3.ITEM / "spectra" / tb / "seg*.npz")))]
assert len(za) == len(zb) == 9
d = xr.open_dataset(glob.glob(f"{F.TOP}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0], engine="h5netcdf")
wave = d.wave_1d.values
d.close()
t = np.concatenate([a["time"] for a in za]) + 2400000.5
S = fit3.shapes(t)
rng = np.random.default_rng(9)
lines = [f"{tb} minus {ta}: paired depth-change slope (ppm/um) +- block bootstrap (L 20); mean change (ppm)"]
for arm in sorted(k for k in za[0].files if k.endswith(("_box", "_opt")) and k in zb[0].files):
    b = "frac" if arm.startswith("PG") else "whole"
    fn = fit3.frac_pixel_bin if b == "frac" else fit3.whole_pixel_bin
    la = fn(np.concatenate([q[arm] for q in za]), np.concatenate([q[arm + "e"] for q in za]), wave)[0]
    lb = fn(np.concatenate([q[arm] for q in zb]), np.concatenate([q[arm + "e"] for q in zb]), wave)[0]
    s, e, m = fit3.paired_boot(lb, la, S, t, rng)
    lines.append(f"{arm:16s} {b:5s} {s:+7.1f} +- {e:5.1f}   mean {m:+6.1f}")
    print(lines[-1], flush=True)
open(fit3.ITEM / "logs" / f"cross_{tb}_minus_{ta}.log", "w").write("\n".join(lines) + "\n")
