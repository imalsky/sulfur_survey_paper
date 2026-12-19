"""Compare the spectrum of an injected run with the spectrum of the unchanged run, bin by bin, against limits.

usage: compare_injection.py ORIG_SPECTRUM_CSV INJECTED_SPECTRUM_CSV DEPTH_TABLE_CSV SPECDATA_H5 STAGE3_RECORD OUT_CSV
       [MASKED_WAVELENGTHS_JSON]

The two spectra are driver products (columns wave_low, wave_hig, rp/rs, in microns and as a radius ratio). The
recovered change of a bin is the depth of the injected run minus the depth of the unchanged run.

Per bin it also reports z = (recovered - expected) / bin error, with the bin error of the injected run's fit
(2 Rp/R* times the mean of its two Rp/R* errors): mean, scatter, chi-square and bins beyond Z_FLAG. Both runs
share their photons, so z scatters far below 1 by design; the mean of recovered - expected is also given with
the error from the scatter of the bins.

DEPTH_TABLE_CSV is the injected depth change (wave_um, delta_depth_ppm), as make_tables.py writes it; each
column named feature_* holds one feature alone (the structured table). The expected change of a bin is the
table at each detector column's wavelength (as inject_uncal.py injects it), averaged with the weights of the
driver's bin: the stellar flux of each column (time median of the Stage 3 optimal spectrum, SPECDATA_H5), over
the columns inside the bin and not in the masked_columns of the driver's Stage 3 record (STAGE3_RECORD, the
STAGE3_COMPLETE file of that Stage 3 run), nor in the visit's masked_wavelengths_um ([lowest, highest] um pairs,
MASKED_WAVELENGTHS_JSON, which the driver adds to the Stage 4 column mask).

One least-squares fit: recovered - expected continuum = offset + slope * (wave - mean wave)
+ sum_k amplitude_k * template_k, where the continuum is the table less its fitted features and template_k is
the expected change of feature k alone. A perfect recovery gives offset 0, slope 0 and every amplitude 1. With no
feature the offset is the mean of recovered minus expected. A feature is fitted on a detector whose bins hold
its centre; otherwise it is reported as not on this detector. Errors come from the scatter of the fit
residuals: both runs share their photons, so the bin errors of the fits do not apply to the difference.

Writes OUT_CSV (per bin), prints the summary and exits non-zero when a limit is missed.
"""

import json
import pathlib
import sys

import h5py
import numpy as np
import pandas as pd

PPM = 1.0e6
EDGE_TOL_UM = 1.0e-6  # the two runs use the same bin grid
FEATURE_PREFIX = "feature_"
# Limits of the test (outside review of the test design, notes.md "Raw-ramp injection tool and test design")
OFFSET_LIMIT_PPM = 10.0
SLOPE_LIMIT_PPM_PER_UM = 5.0
FEATURE_LIMIT_PPM = 10.0  # |amplitude - 1| x injected peak
Z_FLAG = 3.0  # bins with |z| beyond this are listed


def spectrum(path: pathlib.Path) -> pd.DataFrame:
    """Bin edges in microns, depths and depth errors in ppm of one driver spectrum file."""
    d = pd.read_csv(path)
    err = 2 * d["rp/rs"] * 0.5 * (d["rp/rs_err_low"] + d["rp/rs_err_hih"]) * PPM
    out = pd.DataFrame({"lo": d["wave_low"], "hi": d["wave_hig"], "depth_ppm": d["rp/rs"] ** 2 * PPM, "err_ppm": err})
    if not np.all(np.isfinite(out.to_numpy())):
        raise ValueError(f"{path}: a bin edge or depth is not finite")
    return out


def column_weights(
    specdata: pathlib.Path, record: pathlib.Path, lo: np.ndarray, hi: np.ndarray, ranges: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Wavelength (um) and bin weight of every detector column; weight 0 if masked or in no bin [lo, hi)."""
    masked = json.loads(record.read_text())["masked_columns"]
    with h5py.File(specdata, "r") as f:
        x = np.asarray(f["x"][:])
        wave = np.asarray(f["wave_1d"][:], dtype=np.float64)
        flux = np.where(np.asarray(f["optmask"][:], dtype=bool), np.nan, np.asarray(f["optspec"][:], dtype=np.float64))
    if flux.ndim == 3:  # a SOSS SpecData file (soss_to_specdata.py) holds one order on a trailing axis
        if flux.shape[2] != 1:
            raise ValueError(f"{specdata}: optspec has {flux.shape[2]} orders; expected one")
        flux = flux[..., 0]
    flux = np.nanmedian(flux, axis=0)
    if flux.shape != x.shape:
        raise ValueError(f"{specdata}: optspec has {flux.size} columns per integration and x has {x.size}")
    # the driver's in_published_mask: closed ranges
    published = np.any((wave[:, None] >= ranges[:, 0]) & (wave[:, None] <= ranges[:, 1]), axis=1)
    used = np.logical_not(np.isin(x, masked) | published) & np.any((wave >= lo[:, None]) & (wave < hi[:, None]), axis=0)
    bad = used & np.logical_not(np.isfinite(flux) & (flux > 0))
    if bad.any():
        raise ValueError(f"{specdata}: unmasked columns {x[bad].tolist()} in the bins have no positive median flux")
    return wave, np.where(used, flux, 0.0)


def bin_means(lo: np.ndarray, hi: np.ndarray, wave: np.ndarray, weight: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Weighted mean of per-column values over each bin [lo, hi) (the driver's Eureka! Stage 4 rule)."""
    out = np.empty(len(lo))
    for i, (a, b) in enumerate(zip(lo, hi, strict=True)):
        w = np.where((wave >= a) & (wave < b), weight, 0.0)
        if w.sum() <= 0:
            raise ValueError(f"bin {a}-{b} um has no unmasked column")
        out[i] = np.sum(w * values) / w.sum()
    return out


def main() -> None:
    """Write the per-bin table, print the summary and exit non-zero when a limit is missed."""
    if len(sys.argv) not in (7, 8):
        raise SystemExit(__doc__)
    ranges = np.asarray(json.loads(sys.argv[7]) if len(sys.argv) == 8 else [], dtype=np.float64).reshape(-1, 2)
    orig, injected = spectrum(pathlib.Path(sys.argv[1])), spectrum(pathlib.Path(sys.argv[2]))
    table = pd.read_csv(sys.argv[3])
    if (
        len(orig) != len(injected)
        or np.abs(orig[["lo", "hi"]].to_numpy() - injected[["lo", "hi"]].to_numpy()).max() > EDGE_TOL_UM
    ):
        raise ValueError(f"the two spectra are on different bins: {len(orig)} and {len(injected)} rows")
    lo, hi = orig["lo"].to_numpy(), orig["hi"].to_numpy()
    wave_col, weight = column_weights(pathlib.Path(sys.argv[4]), pathlib.Path(sys.argv[5]), lo, hi, ranges)
    tw = table["wave_um"].to_numpy()
    inside = weight > 0
    if wave_col[inside].min() < tw[0] or wave_col[inside].max() > tw[-1]:
        raise ValueError(
            f"{sys.argv[3]} spans {tw[0]}-{tw[-1]} um; the bins hold columns at "
            f"{wave_col[inside].min():.4f}-{wave_col[inside].max():.4f} um"
        )

    def expect(name: str) -> np.ndarray:
        return bin_means(lo, hi, wave_col, weight, np.interp(wave_col, tw, table[name].to_numpy()))

    expected = expect("delta_depth_ppm")
    names = [c for c in table.columns if c.startswith(FEATURE_PREFIX)]
    templates = {c: expect(c) for c in names}
    recovered = (injected["depth_ppm"] - orig["depth_ppm"]).to_numpy()
    mid = 0.5 * (lo + hi)
    sigma = injected["err_ppm"].to_numpy()
    if np.any(sigma <= 0):
        raise ValueError(f"{sys.argv[2]}: bins {np.flatnonzero(sigma <= 0).tolist()} have no positive depth error")
    z = (recovered - expected) / sigma
    out = pd.DataFrame({"wave_low": lo, "wave_hig": hi, "expected_ppm": expected, "recovered_ppm": recovered,
                        "bin_error_ppm": sigma, "z": z})
    for c in names:
        out[f"expected_{c}"] = templates[c]
    out.to_csv(sys.argv[6], index=False, float_format="%.3f")

    fitted, peaks = [], {}
    for c in names:
        k = int(np.argmax(np.abs(table[c].to_numpy())))
        centre, peaks[c] = tw[k], float(table[c].iloc[k])
        if lo.min() <= centre < hi.max():
            fitted.append(c)
        else:
            print(f"{c}: centre {centre:.3f} um not on this detector's bins ({lo.min():.3f}-{hi.max():.3f} um)")
    design = np.column_stack([np.ones_like(mid), mid - mid.mean()] + [templates[c] for c in fitted])
    y = recovered - (expected - sum((templates[c] for c in fitted), np.zeros_like(expected)))
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ coef
    n, p = design.shape
    if n <= p:
        raise ValueError(f"{n} bins for {p} fitted parameters")
    err = np.sqrt(np.diag(np.sum(resid**2) / (n - p) * np.linalg.inv(design.T @ design)))

    miss = recovered - expected
    print(
        f"bins {n}; expected change {expected.min():.1f} to {expected.max():.1f} ppm, mean {expected.mean():.1f} ppm; "
        f"recovered mean {recovered.mean():.1f} ppm"
    )
    print(
        f"recovered minus expected: mean {miss.mean():+.1f} ppm, standard deviation {miss.std(ddof=1):.1f} ppm, "
        f"largest {np.abs(miss).max():.1f} ppm"
    )
    print(
        f"mean of recovered minus expected {miss.mean():+.2f} +- {miss.std(ddof=1) / np.sqrt(n):.2f} ppm; recovered "
        f"over expected (summed) {recovered.sum() / expected.sum():.4f}; bin errors {sigma.min():.0f} to "
        f"{sigma.max():.0f} ppm, median {np.median(sigma):.0f} ppm"
    )
    beyond = np.flatnonzero(np.abs(z) > Z_FLAG)
    print(
        f"z = (recovered - expected) / bin error: mean {z.mean():+.4f}, standard deviation {z.std(ddof=1):.4f}, "
        f"largest |z| {np.abs(z).max():.4f}, chi-square {np.sum(z**2):.4f} for {n} bins; bins beyond {Z_FLAG:g}: "
        + (", ".join(f"{mid[i]:.3f} um ({z[i]:+.2f})" for i in beyond) or "none")
    )
    print(f"fit offset {coef[0]:+.2f} +- {err[0]:.2f} ppm at {mid.mean():.3f} um")
    print(f"fit slope {coef[1]:+.2f} +- {err[1]:.2f} ppm/um")
    print(f"fit residuals: standard deviation {np.sqrt(np.sum(resid**2) / (n - p)):.2f} ppm")
    checks = {
        f"|offset| <= {OFFSET_LIMIT_PPM:g} ppm": abs(coef[0]) <= OFFSET_LIMIT_PPM,
        f"|slope| <= {SLOPE_LIMIT_PPM_PER_UM:g} ppm/um": abs(coef[1]) <= SLOPE_LIMIT_PPM_PER_UM,
    }
    for c, a, e in zip(fitted, coef[2:], err[2:], strict=True):
        print(
            f"{c}: amplitude {a:.3f} +- {e:.3f}, recovered peak {a * peaks[c]:+.1f} +- {e * abs(peaks[c]):.1f} ppm "
            f"of {peaks[c]:+.1f} ppm injected"
        )
        checks[f"{c}: |amplitude - 1| x peak <= {FEATURE_LIMIT_PPM:g} ppm"] = (
            abs(a - 1.0) * abs(peaks[c]) <= FEATURE_LIMIT_PPM
        )
    for name, ok in checks.items():
        print(f"{'pass' if ok else 'MISSED'}: {name}")
    if not all(checks.values()):
        print("FAILED")
        raise SystemExit(1)
    print("PASSED")


if __name__ == "__main__":
    main()
