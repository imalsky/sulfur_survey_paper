"""Does a cosmic-ray rule give the same WASP-15b spectrum however the visit is cut into files?

usage: recut_compare.py RECUT_DIR RULE [RULE ...]      (after lsq_depths.py has run on every RULE_CUT folder)
For each rule and detector, each cut is compared with cut A (the archive's files), in the published bin errors:
the weighted mean depth of the detector (a stand-in for the white depth), the SO2 band contrast (bins centred at
3.95-4.10 um against 3.82-3.92 and 4.15-4.25 um, NRS2 only), the largest change of one bin, and the step in the
summed light curve at the file boundaries of either cut (20 integrations each side, cut over cut A): the largest
one, and the 95th percentile of the same step taken away from every boundary.
"""

import pathlib
import sys

import numpy as np
import xarray as xr

root, rules = pathlib.Path(sys.argv[1]), sys.argv[2:]
RECORD = pathlib.Path(__file__).resolve().parents[3] / "records" / "published_spectra" / "raw" / "zenodo_14779026"
CUTS = {"A": (230, 230, 225), "B": (343, 342), "C": (137,) * 5, "D": (77,) + (76,) * 8}
BAND, SIDES = (3.95, 4.10), ((3.82, 3.92), (4.15, 4.25))
EDGE = 20  # integrations each side of a file boundary
PPM = 1e6

centre, _, _, err_lo, err_hi = np.loadtxt(
    RECORD / "transmission_spectra" / "Eureka_r1" / "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    unpack=True,
)
gap = int(np.argmax(np.diff(centre)))
rows = {"nrs1": slice(0, gap + 1), "nrs2": slice(gap + 1, None)}
error = 0.5 * (err_lo + err_hi)


def white(folder: pathlib.Path, det: str, arm: str) -> np.ndarray:
    """Return the summed light curve of the newest Stage 4 file of an arm, each bin normalised by its median."""
    files = sorted((folder / det / f"Stage4_{arm}_R100").glob("S4_*/ap*/*LCData.h5"), key=lambda p: p.stat().st_mtime)
    with xr.open_dataset(files[-1], engine="h5netcdf") as ds:
        flux = np.where(ds["mask"].to_numpy().astype(bool), np.nan, ds["data"].to_numpy())
    flux = flux / np.nanmedian(flux, axis=1, keepdims=True)
    return np.nanmean(flux, axis=0)


for arm in ("shipped", "shippedsig5"):
    print(f"\nbinned clip arm: {arm}")
    print(
        "rule   det  cut   mean-depth diff (ppm, sigma)   SO2 contrast diff (ppm, sigma)   largest bin (sigma)   "
        "largest boundary step (ppm), 95 % away from boundaries"
    )
    for rule in rules:
        for det in ("nrs1", "nrs2"):
            wl, err = centre[rows[det]], error[rows[det]]
            weight = 1 / err**2
            base_file = root / f"{rule}_A" / f"lsq_depths_R100_{det}_{arm}.txt"
            if not base_file.exists():
                continue
            base, base_white = np.loadtxt(base_file), white(root / f"{rule}_A", det, arm)
            for cut in ("B", "C", "D"):
                f = root / f"{rule}_{cut}" / f"lsq_depths_R100_{det}_{arm}.txt"
                if not f.exists():
                    continue
                diff = np.loadtxt(f) - base
                mean, mean_err = np.sum(weight * diff) / weight.sum(), 1 / np.sqrt(weight.sum())
                text = f"{rule:6s} {det} {cut}   {mean * PPM:+8.1f} {mean / mean_err:+6.2f}"
                band = (wl >= BAND[0]) & (wl <= BAND[1])
                side = np.zeros(wl.size, bool)
                for lo, hi in SIDES:
                    side |= (wl >= lo) & (wl <= hi)
                if band.any() and side.any():
                    contrast = diff[band].mean() - diff[side].mean()
                    c_err = np.sqrt(np.mean(err[band] ** 2) / band.sum() + np.mean(err[side] ** 2) / side.sum())
                    text += f"   {contrast * PPM:+18.1f} {contrast / c_err:+6.2f}"
                else:
                    text += " " * 28
                text += f"   {np.abs(diff / err).max():18.2f}"
                ratio = white(root / f"{rule}_{cut}", det, arm) / base_white
                edges = sorted(set(np.cumsum(CUTS[cut])[:-1]) | set(np.cumsum(CUTS["A"])[:-1]))

                def step_at(i: int) -> float:
                    """Return the change of the ratio across integration i, EDGE integrations each side."""
                    return float(np.nanmean(ratio[i : i + EDGE]) - np.nanmean(ratio[i - EDGE : i]))

                step, edge = max(((step_at(e), e) for e in edges), key=lambda pair: abs(pair[0]))
                away = [
                    abs(step_at(i)) for i in range(EDGE, ratio.size - EDGE) if min(abs(i - e) for e in edges) >= EDGE
                ]
                print(text + f"   {step * PPM:+14.1f} at {edge}, {np.percentile(away, 95) * PPM:5.1f}")
