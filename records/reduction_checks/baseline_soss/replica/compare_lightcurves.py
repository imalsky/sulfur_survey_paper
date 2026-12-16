"""Bin two SOSS Stage 3 box-spectra files into light curves with the record's rule and compare them.

usage: python -I compare_lightcurves.py OURS REFERENCE [--bins BINS.csv] [--first-run DIR] [--csv OUT.csv]

The rule is the record's Reduction/create_lcurves.py (read, not imported), written again in unpack, select, bin_order
and normalise. Reports per order whether the two bin grids are identical, and per bin and for the white light curve
the largest and median |ours - ref| over integrations in ppm. --bins checks REFERENCE's bin edges against the record's
transspec.csv edges (bins_standard.csv). The record holds no binned light curves of its standard run (fit_lcurves/
holds only transspec.csv); --first-run DIR compares OURS with the unbinned first-pass curves it does hold
(first_run/spectral_lightcurve_order{1,2}.npy, white_lcurve_order1.npy, made by first_run/make_lcurves.ipynb).
Inputs are only read; run with -I.
"""

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

N_INTS = 254
R_BIN = 125
ORDER1_PIX = (5, -5)
ORDER2_WAVE = (0.6, 0.85)
EDGE_RTOL = 1e-7  # bins_standard.csv prints edges to 9 decimals

log = logging.getLogger("compare_lightcurves")


def baseline_mask() -> np.ndarray:
    """Return the record's baseline integrations: all but integration 0 and the transit, 95 to -52."""
    m = np.full(N_INTS, fill_value=True)
    m[0] = False
    m[95:-52] = False
    return m


def unpack(path: Path) -> dict[int, dict[str, np.ndarray]]:
    """Return, per order, wave_low, wave_high, wave, flux and flux_err of a Stage 3 file (create_lcurves unpack)."""
    out = {}
    with fits.open(path) as hdul:
        for order in (1, 2):
            c = (order - 1) * 4
            low = np.asarray(hdul[1 + c].data, dtype=float)
            if not np.allclose(low, low[0], equal_nan=True):
                raise SystemExit(f"{path}: wavelength rows of order {order} differ")
            d = {"wave_low": low[0], "wave_high": np.asarray(hdul[2 + c].data[0], dtype=float)}
            d["flux"] = np.asarray(hdul[3 + c].data, dtype=float)
            d["flux_err"] = np.asarray(hdul[4 + c].data, dtype=float)
            d["wave"] = (d["wave_low"] + d["wave_high"]) / 2
            out[order] = d
    if out[1]["flux"].shape[0] != N_INTS:
        raise SystemExit(f"{path}: {out[1]['flux'].shape[0]} integrations, the record's rule is for {N_INTS}")
    return out


def cut(d: dict[str, np.ndarray], j: int, k: int) -> dict[str, np.ndarray]:
    """Keep columns j:k of every array (last axis)."""
    return {key: v[..., j:k] for key, v in d.items()}


def select(spec: dict[int, dict[str, np.ndarray]]) -> dict[int, dict[str, np.ndarray]]:
    """Keep order 1 columns 5 to -5, then order 2 from argmax(wave < 0.85) to argmax(wave < 0.6) - 1.

    As create_lcurves.py select_pixrange and select_waverange; the wavelength axis decreases with column.
    """
    wave2 = spec[2]["wave"]
    j = int(np.argmax(wave2 < ORDER2_WAVE[1]))
    k = int(np.argmax(wave2 < ORDER2_WAVE[0])) - 1
    return {1: cut(spec[1], *ORDER1_PIX), 2: cut(spec[2], j, k)}


def bin_order(d: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Bin one order at R_BIN with the record's specres_binner rule; return edges, flux and error (ints x bins).

    Ideal centres start at the shortest wavelength and grow by (2R+1)/(2R-1) up to the longest; each ideal edge is
    snapped to the nearest pixel edge; a bin's flux is the nansum of its pixels, its error sqrt(nansum(err^2)).
    """
    low, high, flux, err = d["wave_low"], d["wave_high"], d["flux"].T, d["flux_err"].T
    ii = np.argsort(np.nanmean([low, high], axis=0))
    low, high, flux, err = low[ii], high[ii], flux[ii], err[ii]
    wave = np.nanmean([low, high], axis=0)
    ideal, w = [], wave[0]
    while w < wave[-1]:
        ideal.append(w)
        w *= (2 * R_BIN + 1) / (2 * R_BIN - 1)
    ideal = np.array(ideal)
    half = np.diff(ideal) / 2
    ideal_low = ideal - np.concatenate([[half[0]], half])
    ideal_high = ideal + np.concatenate([half, [half[-1]]])
    i_low = np.array([np.argmin(np.abs(low - x)) for x in ideal_low])
    i_up = np.array([np.argmin(np.abs(high - x)) for x in ideal_high])
    bflux = np.array([np.nansum(flux[a : b + 1], axis=0) for a, b in zip(i_low, i_up, strict=True)])
    berr = np.array([np.sqrt(np.nansum(err[a : b + 1] ** 2, axis=0)) for a, b in zip(i_low, i_up, strict=True)])
    return {"wave_low": low[i_low], "wave_high": high[i_up], "flux": bflux.T, "flux_err": berr.T}


def normalise(flux: np.ndarray) -> np.ndarray:
    """Divide each column (or a 1-D curve) by its nanmean over the baseline integrations."""
    return flux / np.nanmean(flux[baseline_mask()], axis=0)


def baseline_scale(flux: np.ndarray) -> np.ndarray:
    """Return the nanmean over the baseline integrations, the divisor of flux and error (create_lcurves 261-276)."""
    return np.nanmean(flux[baseline_mask()], axis=0)


def light_curves(path: Path) -> dict[int, dict[str, np.ndarray]]:
    """Return per order the bin edges, normalised binned and white light curves and their normalised errors.

    White curve: nansum of the selected columns, error sqrt(nansum(err^2)) (create_lcurves make_white_lcurves).
    """
    spec = select(unpack(path))
    out = {}
    for order, d in spec.items():
        b = bin_order(d)
        white, white_err = np.nansum(d["flux"], axis=1), np.sqrt(np.nansum(d["flux_err"] ** 2, axis=1))
        sb, sw = baseline_scale(b["flux"]), baseline_scale(white)
        out[order] = {"wave_low": b["wave_low"], "wave_high": b["wave_high"], "binned": b["flux"] / sb,
                      "binned_err": b["flux_err"] / sb, "white": white / sw, "white_err": white_err / sw}  # fmt: skip
    return out


def times(path: Path) -> np.ndarray:
    """Return the Time extension of a Stage 3 file (create_lcurves reads it as hdul[9])."""
    with fits.open(path) as hdul:
        return np.asarray(hdul["Time"].data, dtype=float)


def ppm_stats(ours: np.ndarray, ref: np.ndarray) -> tuple[float, float]:
    """Return the largest and median |ours - ref| in ppm along the first axis (per column if 2-D)."""
    diff = np.abs(ours - ref) * 1e6
    return np.nanmax(diff, axis=0), np.nanmedian(diff, axis=0)


def check_bins(lc: dict[int, dict[str, np.ndarray]], bins_csv: Path) -> None:
    """Compare the bin edges with the record's transspec.csv edges listed in bins_standard.csv."""
    with bins_csv.open() as f:
        rows = list(csv.DictReader(f))
    for order in (1, 2):
        lo = np.array([float(r["wave_low_um"]) for r in rows if int(r["order"]) == order])
        hi = np.array([float(r["wave_high_um"]) for r in rows if int(r["order"]) == order])
        ours_lo, ours_hi = lc[order]["wave_low"], lc[order]["wave_high"]
        same = (
            ours_lo.size == lo.size
            and np.allclose(ours_lo, lo, rtol=EDGE_RTOL)
            and np.allclose(ours_hi, hi, rtol=EDGE_RTOL)
        )
        log.info("order %d bins: %d here, %d in %s; edges equal: %s", order, ours_lo.size, lo.size, bins_csv.name, same)


def compare_first_run(ours: Path, first_run: Path) -> None:
    """Compare OURS, normalised unbinned, with the record's first-pass light curves made by its notebook.

    The notebook's white curve of order 1 sums all columns: its pixel cut is overwritten by its next line.
    """
    spec = unpack(ours)
    for order in (1, 2):
        theirs = np.load(first_run / f"spectral_lightcurve_order{order}.npy")
        mx, md = ppm_stats(normalise(spec[order]["flux"]), theirs)
        log.info("first pass, unbinned order %d: worst column max %.1f ppm, median of column medians %.1f ppm",
                 order, np.nanmax(mx), np.nanmedian(md))  # fmt: skip
    white = normalise(np.nansum(spec[1]["flux"], axis=1))
    mx, md = ppm_stats(white, np.load(first_run / "white_lcurve_order1.npy"))
    log.info("first pass, white order 1 (all columns): max %.2f ppm, median %.2f ppm", mx, md)


def main() -> None:
    """Build both sets of light curves, compare them, and run the optional checks."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ours", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--bins", type=Path, help="bins_standard.csv: check REFERENCE's bins against the record's")
    parser.add_argument("--first-run", type=Path, help="the record's first_run folder: compare OURS with its curves")
    parser.add_argument("--csv", type=Path, help="write per-bin rows to this CSV file")
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(message)s")
    a, b = light_curves(args.ours), light_curves(args.reference)
    if args.bins is not None:
        check_bins(b, args.bins)
    rows = []
    for order in (1, 2):
        same = a[order]["wave_low"].size == b[order]["wave_low"].size and all(
            np.array_equal(a[order][k], b[order][k]) for k in ("wave_low", "wave_high")
        )
        log.info("order %d: %d bins here, %d in reference, identical grids: %s",
                 order, a[order]["wave_low"].size, b[order]["wave_low"].size, same)  # fmt: skip
        mx, md = ppm_stats(a[order]["white"], b[order]["white"])
        log.info("order %d white: max %.2f ppm, median %.2f ppm", order, mx, md)
        if not same:
            log.info("order %d: bin grids differ, binned curves not compared", order)
            continue
        mx, md = ppm_stats(a[order]["binned"], b[order]["binned"])
        log.info("order %d binned: worst bin max %.2f ppm, median of bin medians %.2f ppm",
                 order, np.nanmax(mx), np.nanmedian(md))  # fmt: skip
        rows += [
            {"order": order, "bin": i, "wave_low_um": lo, "wave_high_um": hi, "max_ppm": x, "median_ppm": m}
            for i, (lo, hi, x, m) in enumerate(zip(a[order]["wave_low"], a[order]["wave_high"], mx, md, strict=True))
        ]
    if args.first_run is not None:
        compare_first_run(args.ours, args.first_run)
    if args.csv is not None and rows:
        with args.csv.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
