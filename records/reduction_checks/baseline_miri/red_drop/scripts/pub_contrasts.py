"""Band contrasts of every published MIRI LRS transit spectrum on disk (diagonal errors; descriptive only).

Bands: 9.0-10.0, 10.0-10.5, 10.5-11.0, 11.0-12.0 um, bins whose centre falls inside. Prints each band minus 9-10 um,
in ppm and as a fraction of the 5-7.5 um depth.
"""

import glob
from pathlib import Path

import numpy as np
import xarray as xr

D = Path(__file__).resolve().parents[5] / "records/published_spectra"


def tbl(fn):
    """Read an archive .tbl spectrum as wavelength, depth and error (ppm), beyond 4.5 um."""
    rows = []
    for ln in open(fn):
        if ln.startswith("\\") or ln.startswith("|"):
            continue
        p = ln.split()
        if len(p) > 4 and p[2] != "null":
            rows.append((float(p[0]), float(p[2]) * 1e4, float(p[3]) * 1e4))
    a = np.array(rows)
    return a[a[:, 0] > 4.5]


def csvref(fn):
    """Read a reference csv of Rp/R* and its errors as wavelength, depth and error (ppm)."""
    a = np.loadtxt(fn, delimiter=",", skiprows=1)
    rp, e = a[:, 4], 0.5 * (a[:, 5] + a[:, 6])
    return np.vstack([a[:, 1], rp**2 * 1e6, 2 * rp * e * 1e6]).T


def nc(fn, dv, ev, wv):
    """Read the depth, error and wavelength variables of a netCDF spectrum as wavelength, depth and error (ppm)."""
    d = xr.open_dataset(fn)
    return np.vstack([d[wv].values, d[dv].values * 1e6, d[ev].values * 1e6]).T


sets = {}
for i, lab in [(1, "SPARTA"), (2, "Tiberius"), (3, "Eureka!")]:
    sets[f"WASP-39b {lab}"] = tbl(f"{D}/raw/WASP-39b/WASP_39_b_3.11466_5352_{i}.tbl")
for i in (1, 2, 3):
    sets[f"WASP-107b Dyrek {i}"] = tbl(f"{D}/raw/WASP-107b/WASP_107_b_3.12045_5285_{i}.tbl")
sets["WASP-107b Welbanks"] = tbl(f"{D}/raw/WASP-107b/WASP_107_b_3.12045_5453_1.tbl")
for i in (1, 2):
    sets[f"HAT-P-12b Heinke {i}"] = tbl(f"{D}/raw/HAT-P-12b/HAT_P_12_b_3.10993_6155_{i}.tbl")
sets["HD209458b Chubb"] = csvref(f"{D}/pass_bar_references/HD209458b/MIRI_LRS_Chubb.csv")
leaf = np.loadtxt(f"{D}/raw/HD209458b/hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)
for k in range(4):
    sets[f"HD209458b leaf {k + 1}"] = np.vstack([leaf[:, 0], leaf[:, 1 + 2 * k] * 1e6, leaf[:, 2 + 2 * k] * 1e6]).T
sets["WASP-80b Triantafillides"] = csvref(f"{D}/pass_bar_references/WASP-80b/MIRI_LRS_Triantafillides.csv")
w17 = f"{D}/raw/zenodo_8360121_WASP-17b_MIRI/unpacked"
sets["WASP-17b ExoTiC-MIRI"] = nc(
    glob.glob(f"{w17}/ExoTiC-MIRI/ExoTiC-MIRI/*bin0.25*.nc")[0],
    "transit_depth",
    "transit_depth_error",
    "central_wavelength",
)
try:
    d = xr.open_dataset(glob.glob(f"{w17}/Eureka!/Eureka!/*025bins_28channels.nc")[0])
    names = list(d.data_vars) + list(d.coords)
    print("WASP-17b Eureka! variables:", names)
except Exception as exc:  # report, do not hide
    print("WASP-17b Eureka! not read:", exc)


def wm(a, lo, hi):
    """Inverse-variance mean depth, its error and the bin count over points with wavelength in [lo, hi)."""
    s = (a[:, 0] >= lo) & (a[:, 0] < hi) & np.isfinite(a[:, 1])
    if s.sum() == 0:
        return np.nan, np.nan, 0
    w = 1 / a[s, 2] ** 2
    return np.sum(a[s, 1] * w) / w.sum(), w.sum() ** -0.5, int(s.sum())


print(
    f"{'spectrum':28s} {'5-7.5':>7s} {'9-10':>7s} | {'10-10.5':>13s} {'10.5-11':>13s} {'11-12':>13s} (minus 9-10, ppm) "
    " red end"
)
for k, a in sets.items():
    a = a[np.argsort(a[:, 0])]
    ref = wm(a, 5, 7.5)
    m910 = wm(a, 9, 10)
    out = []
    for lo, hi in [(10, 10.5), (10.5, 11), (11, 12)]:
        m = wm(a, lo, hi)
        out.append(f"{m[0] - m910[0]:+6.0f}+-{np.hypot(m[1], m910[1]):4.0f}" if m[2] else f"{'--':>13s}")
    print(f"{k:28s} {ref[0]:7.0f} {m910[0]:7.0f} | " + " ".join(out) + f"   {a[:, 0].max():.2f}")
