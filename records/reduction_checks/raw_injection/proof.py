"""Checks of inject_uncal.py on a cut segment: control file, linearity model, and Stage 1 comparison.

usage:
  proof.py ecf S1_TEMPLATE OUT_DIR TOPDIR IGNORE_LOW        write the driver's Stage 1 control file, one CPU
  proof.py linearity UNCAL SUPERBIAS LINEARITY COLUMNS_CSV CSV_OUT   jwst steps against this tool's polynomial
  proof.py hdus ORIG_UNCAL INJ_UNCAL                         which HDUs changed
  proof.py columns UNCAL SPECDATA                           shift between uncal columns and Stage 3 x
  proof.py compare ORIG_TOPDIR INJ_TOPDIR UNCAL COLUMNS_CSV ORBIT PERIOD LD_CSV DEPTH_CSV SPECDATA CSV_OUT
"""

import csv
import logging
import string
import sys
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits
from inject_uncal import (
    MODES,
    _poly,
    _subarray_cut,
    column_plan,
    flux_ratio,
    linearity_coeffs,
    read_orbit,
)
from jwst.dq_init import DQInitStep
from jwst.linearity import LinearityStep
from jwst.refpix import RefPixStep
from jwst.saturation import SaturationStep
from jwst.superbias import SuperBiasStep

LOG = logging.getLogger("proof")
INJECT_HALF_ROWS = MODES["NRS_BRIGHTOBJ"].inject_half_rows
REF_MIN_OFFSET_ROWS = MODES["NRS_BRIGHTOBJ"].ref_min_offset_rows
AP_HALF_ROWS = 4  # Stage 3 aperture half-width of the driver (ap4_bg8)
REF_COLUMNS = (0, 1, 2, 3, 2044, 2045, 2046, 2047)  # NIRSpec reference-pixel columns of SUB2048
JUMP, SATURATED = 4, 2  # jwst DQ bits
CLASS_FRACTION = 0.1  # brightest and faintest tenth of the injected columns


def write_ecf(template: Path, out_dir: Path, topdir: Path, ignore_low: str) -> None:
    """Fill the driver's Stage 1 template for detector nrs1 on one CPU."""
    out_dir.mkdir(parents=True, exist_ok=True)
    text = string.Template(template.read_text()).substitute(
        detector="nrs1",
        ncpu="1",
        ignore_low=ignore_low,
        topdir=f"{topdir}/",
        inputdir="uncal/",
        outputdir="nrs1/Stage1/",
    )
    (out_dir / "S1_proof_nrs1.ecf").write_text(text)


def check_linearity(uncal: Path, superbias: Path, linearity: Path, cols_csv: Path, out: Path) -> None:
    """Compare this tool's linearity polynomial and charge zero point with the jwst steps on the injected window.

    The tool evaluates the polynomial at raw DN minus superbias minus the off-trace level of each group; jwst at
    raw DN minus superbias minus its reference-pixel level. An injected change dL becomes dL * d_jwst / d_tool
    in the pipeline, with d the polynomial slope at each zero point; its flux-weighted mean is the size of that
    choice.
    """
    m = SuperBiasStep.call(SaturationStep.call(DQInitStep.call(str(uncal))))
    ref = RefPixStep.call(m)
    p_jwst = np.array(ref.data, dtype=np.float64)
    lin = LinearityStep.call(ref)
    l_jwst, gdq = np.array(lin.data, dtype=np.float64), lin.groupdq
    with fits.open(uncal) as h:
        head, raw = h[0].header, h["SCI"].data.astype(np.float64)
    coeff, _ = linearity_coeffs(linearity, head)
    p_sb = raw - _subarray_cut(superbias, "SCI", head)
    table = np.genfromtxt(cols_csv, delimiter=",", names=True)
    y = np.arange(raw.shape[2])
    p_rel, l_rel, w_all, ratio_all, off_all = [], [], [], [], []
    for col, c0, n_bad in zip(
        table["column"].astype(int), table["trace_row"].astype(int), table["unchanged_pixels"], strict=True
    ):
        if n_bad > 0:
            continue
        refr = np.abs(y - c0) >= REF_MIN_OFFSET_ROWS
        win = np.abs(y - c0) <= INJECT_HALF_ROWS
        p_tool = p_sb[:, :, :, col] - np.median(p_sb[:, :, refr, col], axis=2)[:, :, None]
        c = coeff[:, :, col][:, None, None, :]
        good = (gdq[:, :, win, col] & SATURATED) == 0
        d_tool = _poly(c[..., win], p_tool[:, :, win])[1]
        d_jwst = _poly(c[..., win], p_jwst[:, :, win, col])[1]
        l_ref = l_jwst[:, :, win, col]
        p_rel.append(np.abs(_poly(c[..., win], p_jwst[:, :, win, col])[0] - l_ref)[good] / np.maximum(l_ref[good], 1))
        excess = np.clip(p_tool[:, :, win], 0, None)
        w_all.append(excess[good])
        ratio_all.append((d_jwst / d_tool - 1.0)[good])
        off_all.append((p_tool[:, :, win] - p_jwst[:, :, win, col])[good])
        l_rel.append((l_ref / np.where(p_jwst[:, :, win, col] > 1000, p_jwst[:, :, win, col], np.nan) - 1)[good])
    w, ratio, off = np.concatenate(w_all), np.concatenate(ratio_all), np.concatenate(off_all)
    rows = [
        ["largest relative |poly(P_jwst) - L_jwst| on the window", f"{np.concatenate(p_rel).max():.3g}"],
        ["median P_tool - P_jwst on the window (DN)", f"{np.median(off):.3g}"],
        ["flux-weighted mean of d_jwst/d_tool - 1", f"{np.sum(w * ratio) / np.sum(w):.3g}"],
        ["99.9th percentile |d_jwst/d_tool - 1|", f"{np.percentile(np.abs(ratio), 99.9):.3g}"],
        [
            "largest linearity correction L/P - 1 on the window at P > 1000 DN",
            f"{np.nanmax(np.concatenate(l_rel)):.4g}",
        ],
        ["largest raw DN above bias on the window", f"{np.max(w):.0f}"],
    ]
    _write(out, ["quantity", "value"], rows)


def _rateints(topdir: Path) -> tuple[np.ndarray, np.ndarray]:
    found = sorted((topdir / "nrs1" / "Stage1").glob("S1_*/*_rateints.fits"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one rateints file under {topdir}, found {found}")
    with fits.open(found[0]) as h:
        return np.array(h["SCI"].data, dtype=np.float64), np.array(h["DQ"].data)


def _write(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    for r in rows:
        LOG.info("%s", ", ".join(str(v) for v in r))


def compare(a: list[str]) -> None:
    """Per-column recovered factor on the aperture, off-trace and reference pixels, and the flags."""
    orig_top, inj_top, uncal, cols_csv = Path(a[0]), Path(a[1]), Path(a[2]), Path(a[3])
    orbit = read_orbit(Path(a[4]), "nrs1", float(a[5]))
    s_orig, dq_orig = _rateints(orig_top)
    s_inj, dq_inj = _rateints(inj_top)
    with fits.open(uncal) as h:
        raw = h["SCI"].data
        t_mid = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        peak = np.median(raw[:, -1].astype(np.float64) - raw[:, 0], axis=0)  # CDS, DN
    _, ny, nx = s_orig.shape
    plan, _ = column_plan(Path(a[7]), Path(a[6]), Path(a[8]), nx)
    f = flux_ratio(t_mid, orbit, plan)
    table = np.genfromtxt(cols_csv, delimiter=",", names=True)
    if not np.array_equal(table["column"].astype(int), plan.columns):
        raise ValueError(f"{cols_csv} does not list the columns this plan injects")
    rows_c = table["trace_row"].astype(int)
    y = np.arange(ny)
    k, peak_col = np.empty(plan.columns.size), np.empty(plan.columns.size)
    got_int, want_int, flux_int = np.zeros(t_mid.size), np.zeros(t_mid.size), np.zeros(t_mid.size)
    for j, (col, c0) in enumerate(zip(plan.columns, rows_c, strict=True)):
        ap = np.abs(y - c0) <= AP_HALF_ROWS
        good = ((dq_orig[:, ap, col] | dq_inj[:, ap, col]) & 1) == 0
        a_orig = np.where(good, s_orig[:, ap, col], 0.0).sum(axis=1)
        a_inj = np.where(good, s_inj[:, ap, col], 0.0).sum(axis=1)
        k[j] = (a_inj - a_orig).sum() / ((f[:, j] - 1.0) * a_orig).sum()
        got_int += a_inj - a_orig
        want_int += (f[:, j] - 1.0) * a_orig
        flux_int += a_orig
        peak_col[j] = peak[ap, col].max()
    order = np.argsort(peak_col)
    n_class = max(1, int(CLASS_FRACTION * order.size))
    delta_ppm = plan.delta_depth / 1e-6
    rows = []
    clean_cols = table["unchanged_pixels"][order] == 0
    clean = order[clean_cols]
    classes = (
        ("all", order),
        ("no unchanged pixel", clean),
        ("with an unchanged pixel", order[np.logical_not(clean_cols)]),
        ("faintest tenth, no unchanged pixel", clean[:n_class]),
        ("brightest tenth, no unchanged pixel", clean[-n_class:]),
    )
    for name, sel in classes:
        rows.append(
            [
                name,
                sel.size,
                f"{peak_col[sel].min():.0f}-{peak_col[sel].max():.0f}",
                f"{np.mean(k[sel]):.6f}",
                f"{np.std(k[sel]) / np.sqrt(sel.size):.2g}",
                f"{np.std(k[sel]):.3g}",
                f"{np.mean((k[sel] - 1) * delta_ppm[sel]):.4g}",
            ]
        )
    inj_rows = np.zeros((ny, nx), bool)
    for col, c0 in zip(plan.columns, rows_c, strict=True):
        inj_rows[max(c0 - INJECT_HALF_ROWS, 0) : c0 + INJECT_HALF_ROWS + 1, col] = True
    off = ~inj_rows
    off[:, list(REF_COLUMNS)] = False
    both = np.isfinite(s_orig) & np.isfinite(s_inj)
    diff = np.where(both, s_inj - s_orig, 0.0)
    nan_change = int((np.isfinite(s_orig) != np.isfinite(s_inj)).sum())
    extra = [
        ["off-trace pixels: largest |rate change| (DN/s)", f"{np.abs(diff[:, off]).max():.3g}"],
        ["reference columns: largest |rate change| (DN/s)", f"{np.abs(diff[:, :, list(REF_COLUMNS)]).max():.3g}"],
        ["pixels whose rate turned NaN or finite", nan_change],
        ["DQ values that differ", int((dq_orig != dq_inj).sum())],
        ["JUMP flags that differ", int(((dq_orig ^ dq_inj) & JUMP > 0).sum())],
        ["SATURATED flags that differ", int(((dq_orig ^ dq_inj) & SATURATED > 0).sum())],
        ["JUMP flags in the original", int((dq_orig & JUMP > 0).sum())],
        ["f-1 range over integrations and columns", f"{(f - 1).min():.6g} to {(f - 1).max():.6g}"],
    ]
    for r in extra:
        LOG.info("%s: %s", r[0], r[1])
    out = Path(a[9])
    _write(out, ["class", "columns", "peak_cds_dn", "mean_k", "err_mean_k", "std_k", "depth_error_ppm"], rows)
    with out.with_name(out.stem + "_flags.csv").open("w", newline="") as fh:
        csv.writer(fh).writerows([["quantity", "value"], *extra])
    with out.with_name(out.stem + "_ints.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t_bmjd", "recovered_fractional_change", "intended_fractional_change"])
        w.writerows(
            [
                [f"{tt:.7f}", f"{g:.9f}", f"{e:.9f}"]
                for tt, g, e in zip(t_mid, got_int / flux_int, want_int / flux_int, strict=True)
            ]
        )
    with out.with_name(out.stem + "_columns.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["column", "wave_um", "peak_cds_dn", "k"])
        w.writerows(
            [
                [c, f"{wv:.5f}", f"{p:.0f}", f"{kk:.6f}"]
                for c, wv, p, kk in zip(plan.columns, plan.wave_um, peak_col, k, strict=True)
            ]
        )


def check_columns(uncal: Path, specdata: Path) -> None:
    """Log the shift between the uncal column profile and the Stage 3 median frame (0 means x is the column)."""
    with fits.open(uncal) as h:
        raw = h["SCI"].data
        prof = np.median(raw[:, -1].astype(np.float64) - raw[:, 0], axis=0).sum(axis=0)
    with h5py.File(specdata, "r") as f:
        x, med = f["x"][:], f["medflux"][:].sum(axis=0)
    seg = prof[x[0] : x[-1] + 1]
    a_, b_ = (seg - seg.mean()) / seg.std(), (med - med.mean()) / med.std()
    lags = np.arange(-20, 21)
    cc = [np.mean(a_[max(0, s) : len(a_) + min(0, s)] * b_[max(0, -s) : len(b_) - max(0, s)]) for s in lags]
    LOG.info("column cross-correlation peaks at shift %d (correlation %.4f)", lags[int(np.argmax(cc))], max(cc))


def check_hdus(orig: Path, inj: Path) -> None:
    """Log whether every HDU but SCI is byte-identical, and which SCI header cards differ."""
    with fits.open(orig) as h0, fits.open(inj) as h1:
        if [x.name for x in h0] != [x.name for x in h1]:
            raise ValueError(f"HDU lists differ: {[x.name for x in h0]} against {[x.name for x in h1]}")
        for x0, x1 in zip(h0, h1, strict=True):
            same_head = x0.header.tostring() == x1.header.tostring()
            same_data = x0.data is None if x1.data is None else np.array_equal(x0.data, x1.data)
            cards = sorted(set(x1.header) - set(x0.header))
            LOG.info(
                "HDU %s: header identical %s (new cards %s), data identical %s", x0.name, same_head, cards, same_data
            )
        changed = h0["SCI"].data != h1["SCI"].data
        LOG.info("SCI values changed in rows %s", np.flatnonzero(changed.any(axis=(0, 1, 3))).tolist())
        LOG.info("SCI values changed in integrations %s", np.flatnonzero(changed.any(axis=(1, 2, 3))).tolist())


def main() -> None:
    """Dispatch."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    a = sys.argv[1:]
    if a and a[0] == "ecf" and len(a) == 5:
        write_ecf(Path(a[1]), Path(a[2]), Path(a[3]), a[4])
    elif a and a[0] == "linearity" and len(a) == 6:
        check_linearity(Path(a[1]), Path(a[2]), Path(a[3]), Path(a[4]), Path(a[5]))
    elif a and a[0] == "hdus" and len(a) == 3:
        check_hdus(Path(a[1]), Path(a[2]))
    elif a and a[0] == "columns" and len(a) == 3:
        check_columns(Path(a[1]), Path(a[2]))
    elif a and a[0] == "compare" and len(a) == 11:
        compare(a[1:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
