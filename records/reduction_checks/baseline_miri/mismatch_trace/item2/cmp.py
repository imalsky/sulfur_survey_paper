"""Compare lsq depths of setups in a run folder against the published Eureka! spectrum and against the first setup
(mean over 20 bins below 10 um, 8 bins past 10 um).  usage: cmp.py RUN name1,name2,..."""
import csv
import pathlib
import sys

import h5py
import numpy as np

run = pathlib.Path(sys.argv[1])
names = sys.argv[2].split(",")
Z = pathlib.Path(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/"
    "unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure2_Spectra/spectra"
)


def pub(n):
    with h5py.File(Z / n) as f:
        return np.array(f["wavelength"]), np.array(f["dppm"]), np.array(f["dppm_error"])


def rd(p):
    with open(p) as f:
        return {r["Parameter"]: {k: float(v) for k, v in r.items() if k != "Parameter"} for r in csv.DictReader(f)}


def depths(setup):
    with h5py.File(next((run / f"Stage4_{setup}").glob("*_LCData.h5"))) as f:
        c = f["wave_mid"][()]
    d = np.full(28, np.nan)
    for p in sorted((run / setup).glob("lsq_chunk*/S5_*/ap*_bg*/S5_lsq_fitparams_ch*.csv")):
        ch = int(p.stem.rsplit("_ch", 1)[1])
        d[ch] = rd(p)["rp"]["Mean"] ** 2 * 1e6
    return c, d


pw, pd_, pe = pub("Eureka!-wasp-39b-spectrum.h5")
res = {}
for n in names:
    c, d = depths(n)
    m = np.array([np.argmin(abs(pw - x)) for x in c])
    assert np.allclose(pw[m], c, atol=1e-3)
    res[n] = (c, d, pd_[m], pe[m])
c0, d0, p0, e0 = res[names[0]]
lo = c0 < 10
hi = np.logical_not(lo)
w = 1 / e0[lo] ** 2
base = d0 - p0
print(f"run {run}: depth minus published Eureka! (ppm)")
print(f"{'setup':24s} {'mean<10um':>10s} {'wmean<10':>10s} {'mean>10um':>10s} {'shift<10':>10s} {'shift>10':>10s}  (shift = against {names[0]})")
for n in names:
    c, d, p, e = res[n]
    diff = d - p
    print(
        f"{n:24s} {diff[lo].mean():+10.1f} {np.sum(w * diff[lo]) / w.sum():+10.1f} {diff[hi].mean():+10.1f} "
        f"{diff[lo].mean() - base[lo].mean():+10.1f} {diff[hi].mean() - base[hi].mean():+10.1f}"
    )
