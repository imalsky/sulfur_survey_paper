"""Emcee 'short' medians (record setup) against the lsq depth and the published Eureka! spectrum, per finished channel."""
import csv
import pathlib

import h5py
import numpy as np

M = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item2")
Z = pathlib.Path(
    "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/"
    "unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure2_Spectra/spectra"
)


def rd(p):
    with open(p) as f:
        return {r["Parameter"]: {k: float(v) for k, v in r.items() if k != "Parameter"} for r in csv.DictReader(f)}


with h5py.File(Z / "Eureka!-wasp-39b-spectrum.h5") as f:
    pw, pd_ = np.array(f["wavelength"]), np.array(f["dppm"])
with h5py.File(next((M / "run/Stage4_record").glob("*_LCData.h5"))) as f:
    c = f["wave_mid"][()]
print(f"{'ch':>3s} {'wave':>7s} {'pub':>8s} {'lsq':>8s} {'emc_med':>8s} {'emc16':>8s} {'emc84':>8s} {'r1lsq':>7s} {'r1med':>7s}")
for ch in range(28):
    e = list((M / "run_short/record").glob(f"short_chunk{ch:02d}/S5_*/ap*_bg*/S5_emcee_fitparams_ch{ch:02d}.csv"))
    l = list((M / "run/record").glob(f"lsq_chunk*/S5_*/ap*_bg*/S5_lsq_fitparams_ch{ch:02d}.csv"))
    if not e or not l:
        continue
    pe, pl = rd(e[0]), rd(l[0])
    pub = pd_[np.argmin(abs(pw - c[ch]))]
    print(
        f"{ch:3d} {c[ch]:7.3f} {pub:8.0f} {pl['rp']['Mean'] ** 2 * 1e6:8.0f} {pe['rp']['50th'] ** 2 * 1e6:8.0f} "
        f"{pe['rp']['16th'] ** 2 * 1e6:8.0f} {pe['rp']['84th'] ** 2 * 1e6:8.0f} {pl['r1']['Mean']:7.1f} {pe['r1']['50th']:7.1f}"
    )

# means: 20 bins < 10 um and 8 bins > 10 um (only channels with both runs)
rows = []
for ch in range(28):
    e = list((M / "run_short/record").glob(f"short_chunk{ch:02d}/S5_*/ap*_bg*/S5_emcee_fitparams_ch{ch:02d}.csv"))
    l = list((M / "run/record").glob(f"lsq_chunk*/S5_*/ap*_bg*/S5_lsq_fitparams_ch{ch:02d}.csv"))
    if e and l:
        pe, pl = rd(e[0]), rd(l[0])
        rows.append((ch, c[ch], pd_[np.argmin(abs(pw - c[ch]))], pl["rp"]["Mean"] ** 2 * 1e6, pe["rp"]["50th"] ** 2 * 1e6,
                     (pe["rp"]["84th"] ** 2 - pe["rp"]["16th"] ** 2) * 1e6 / 2 if pe["rp"]["16th"] > 0 else np.nan))
a = np.array(rows)
for name, sel in (("<10 um", a[:, 1] < 10), (">10 um", a[:, 1] > 10)):
    s = a[sel]
    print(f"{name}: n={len(s)}  lsq-pub {np.mean(s[:, 3] - s[:, 2]):+.1f}  emcee_med-pub {np.mean(s[:, 4] - s[:, 2]):+.1f}  "
          f"emcee_med-lsq {np.mean(s[:, 4] - s[:, 3]):+.1f}  std of (emc-pub) {np.std(s[:, 4] - s[:, 2], ddof=1):.0f}  "
          f"median half-width(16-84) {np.nanmedian(s[:, 5]):.0f}")
