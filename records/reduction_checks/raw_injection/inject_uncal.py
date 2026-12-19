"""Inject a known change of transit depth into the stellar charge of one JWST time-series uncal file.

The real transit stays in the data. Each integration's stellar charge on the trace is multiplied by
f = F(rp^2 + delta) / F(rp^2), the ratio of two batman transit models that differ only in depth, so the
recovered spectrum of the injected file minus that of the original is the injected change. Only the
charge above the off-trace level of each column and group is changed: bias, background, reference pixels,
read noise in the background rows, cosmic rays outside the trace window and every other HDU are left as
they are. The change is made in linearized DN with the CRDS linearity polynomial and converted back to raw
DN, then rounded stochastically so a change below one DN is kept on average. Modes: NIRSpec BOTS, NIRCam grism
time series, MIRI LRS slitless and NIRISS SOSS (MODES). A SOSS file holds two orders: each is injected with its
own wavelengths, orbit and trace rows (--trace-rows), a pixel going to the nearer trace.

usage:
  inject_uncal.py UNCAL OUT --depth-table CSV --ld-table CSV --specdata H5 [H5 ...] --orbit JSON
                  --detector DET [DET ...] --period DAYS [--superbias FITS] --linearity FITS --saturation FITS
                  --seed N [--xd-window LO HI] [--trace-rows CSV]
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import shutil
from dataclasses import dataclass
from pathlib import Path

import batman
import h5py
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.signal import medfilt

LOG = logging.getLogger("inject_uncal")

PPM = 1e-6
DN_MAX = 65535  # largest uint16 raw value
REF_MIN_ROWS = 4  # fewest off-trace rows per column accepted for the reference level
FULL_WIDTH, REF_EDGE = 2048, 4  # an H2RG subarray of full width has 4 reference columns at each end
TRACE_SMOOTH = 11  # columns: Eureka! Stage 1 trace finder window (window_len in the driver's S1 template)
NEWTON_ITERS = 6
NEWTON_TOL_DN = 1e-6  # largest accepted round-trip error of the inverted linearity polynomial
CHUNK_INTS = 100  # integrations processed at once, to bound memory
NO_LIN_CORR = 2**20  # jwst DQ bit: no linearity correction available
NO_SAT_CHECK = 2**21  # jwst DQ bit: no saturation check available
ZERO_FRAME_HDU = "ZEROFRAME"


@dataclass(frozen=True)
class Mode:
    """Trace geometry and detector steps of one mode, by the uncal EXP_TYPE.

    Attributes
    ----------
    inject_half_rows : int
        Rows injected on each side of the trace centre: past the extraction aperture, short of the background.
    ref_min_offset_rows : int
        Smallest distance from a trace centre of a row that sets the per-column, per-group reference level.
    dispaxis : int
        1: dispersion along array columns; 2: along array rows (MIRI LRS), handled by transposing.
    superbias : bool
        jwst subtracts a superbias before the linearity step; MIRI has no superbias step and linearizes raw DN.
    """

    inject_half_rows: int
    ref_min_offset_rows: int
    dispaxis: int
    superbias: bool


MODES = {
    # Stage 1 masks rows c-8..c+7 from the group-level background (expand_mask 8); Stage 3 takes background beyond
    # 8 rows and extracts within 4: six rows keeps every injected pixel out of both even if the trace centre moves
    # one row.
    "NRS_BRIGHTOBJ": Mode(6, 9, 1, True),
    # Driver Stage 3 (targets.toml F322W2 and F444W nrcalong): aperture 9 rows (F444W 5), background beyond 14 (15).
    "NRC_TSGRISM": Mode(12, 15, 1, True),
    # Driver Stage 3 (templates/miri/S3.ecf, targets.toml MIRI_LRS): aperture 5 columns, background beyond 11.
    "MIR_LRS-SLITLESS": Mode(8, 12, 2, False),
    # exoTEDRF box extraction 35 rows wide about each order's centroid (templates/SOSS/run_DMS.yaml extract_width).
    "NIS_SOSS": Mode(20, 23, 1, True),
}


@dataclass(frozen=True)
class ColumnPlan:
    """Per-column injection inputs.

    Attributes
    ----------
    columns : np.ndarray [nc]
        Subarray column indices that are injected.
    wave_um : np.ndarray [nc]
        Wavelength of each column, um.
    delta_depth : np.ndarray [nc]
        Injected change of (Rp/R*)^2, dimensionless.
    u1, u2 : np.ndarray [nc]
        Quadratic limb-darkening coefficients.
    """

    columns: np.ndarray
    wave_um: np.ndarray
    delta_depth: np.ndarray
    u1: np.ndarray
    u2: np.ndarray


@dataclass(frozen=True)
class Orbit:
    """Circular orbit and the original transit radius of one detector (BMJD_TDB days, stellar radii)."""

    t0_bmjd: float
    period_d: float
    a_rs: float
    inc_deg: float
    rp: float


def _read_csv(path: Path, names: list[str]) -> dict[str, np.ndarray]:
    with path.open() as f:
        rows = list(csv.DictReader(row for row in f if not row.startswith("#")))
    if not rows or any(n not in rows[0] for n in names):
        raise ValueError(f"{path} needs a header with columns {names}; found {list(rows[0]) if rows else 'no rows'}")
    out = {n: np.array([float(r[n]) for r in rows], dtype=np.float64) for n in names}
    for n, v in out.items():
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{path}: column {n} holds a non-finite value")
    return out


def column_plan(depth_csv: Path, ld_csv: Path, specdata: Path, ncols: int) -> tuple[ColumnPlan, int]:
    """Pick the injected columns and give each its wavelength, depth change and limb darkening.

    A column is injected when the Stage 3 SpecData gives it a wavelength and it lies inside one bin of the
    limb-darkening table; that bin's coefficients are used, as the fit uses one pair per bin. The depth-change
    table must cover every such column.

    Parameters
    ----------
    depth_csv : Path
        Columns ``wave_um`` (strictly increasing, um) and ``delta_depth_ppm`` (change of (Rp/R*)^2, ppm).
    ld_csv : Path
        Columns ``wave_lo_um``, ``wave_hi_um``, ``u1``, ``u2``: non-overlapping bins, um.
    specdata : Path
        Eureka! Stage 3 ``*_SpecData.h5`` of the same detector: datasets ``x`` (subarray column) and ``wave_1d``
        (um).
    ncols : int
        Columns of the subarray.

    Returns
    -------
    ColumnPlan
        The injected columns.
    int
        Columns with a wavelength but outside every limb-darkening bin, so not injected.
    """
    with h5py.File(specdata, "r") as f:
        x = np.asarray(f["x"][:], dtype=np.int64)
        wave = np.asarray(f["wave_1d"][:], dtype=np.float64)
    if x.min() < 0 or x.max() >= ncols or not np.all(np.isfinite(wave)):
        raise ValueError(f"{specdata}: columns {x.min()}..{x.max()} or wavelengths do not fit a {ncols}-column frame")
    ld = _read_csv(ld_csv, ["wave_lo_um", "wave_hi_um", "u1", "u2"])
    order = np.argsort(ld["wave_lo_um"])
    lo, hi = ld["wave_lo_um"][order], ld["wave_hi_um"][order]
    if np.any(hi <= lo) or np.any(lo[1:] < hi[:-1]):
        raise ValueError(f"{ld_csv}: limb-darkening bins must have hi > lo and must not overlap")
    k = np.searchsorted(lo, wave, side="right") - 1
    inside = (k >= 0) & (wave < hi[np.clip(k, 0, None)])
    dt = _read_csv(depth_csv, ["wave_um", "delta_depth_ppm"])
    if np.any(np.diff(dt["wave_um"]) <= 0):
        raise ValueError(f"{depth_csv}: wave_um must increase strictly")
    w_in = wave[inside]
    if w_in.min() < dt["wave_um"][0] or w_in.max() > dt["wave_um"][-1]:
        raise ValueError(
            f"{depth_csv} spans {dt['wave_um'][0]}-{dt['wave_um'][-1]} um; the limb-darkening bins put "
            f"columns at {w_in.min():.4f}-{w_in.max():.4f} um: extend the depth table"
        )
    plan = ColumnPlan(
        columns=x[inside],
        wave_um=w_in,
        delta_depth=np.interp(w_in, dt["wave_um"], dt["delta_depth_ppm"]) * PPM,
        u1=ld["u1"][order][k[inside]],
        u2=ld["u2"][order][k[inside]],
    )
    return plan, int((~inside).sum())


def read_orbit(path: Path, detector: str, period_d: float) -> Orbit:
    """Read a/R*, inclination, mid-transit time and Rp/R* of one detector from the driver's orbit.json."""
    d = json.loads(path.read_text())["detectors"][detector]
    orbit = Orbit(
        t0_bmjd=float(d["t0_bmjd"]),
        period_d=period_d,
        a_rs=float(d["a_rs"]),
        inc_deg=float(d["inc"]),
        rp=float(d["rp"]),
    )
    if not (period_d > 0 and orbit.a_rs > 1 and 0 < orbit.inc_deg <= 90 and 0 < orbit.rp < 1):
        raise ValueError(f"{path} {detector}: implausible orbit {orbit} with period {period_d} d")
    return orbit


def flux_ratio(t_bmjd: np.ndarray, orbit: Orbit, plan: ColumnPlan) -> np.ndarray:
    """Return f = F(rp^2 + delta) / F(rp^2) for each integration and injected column.

    Parameters
    ----------
    t_bmjd : np.ndarray [nint]
        Mid-integration times, BMJD_TDB days.
    orbit : Orbit
        Orbit and original Rp/R*.
    plan : ColumnPlan
        Depth change and limb darkening per column.

    Returns
    -------
    np.ndarray [nint, nc]
        Flux ratio, dimensionless.
    """
    out = np.empty((t_bmjd.size, plan.columns.size), dtype=np.float64)
    for j in range(plan.columns.size):
        depth_new = orbit.rp**2 + plan.delta_depth[j]
        if depth_new <= 0:
            raise ValueError(f"column {plan.columns[j]}: rp^2 + delta = {depth_new} is not positive")
        p = batman.TransitParams()
        p.t0, p.per, p.a, p.inc, p.ecc, p.w = orbit.t0_bmjd, orbit.period_d, orbit.a_rs, orbit.inc_deg, 0.0, 90.0
        p.limb_dark, p.u = "quadratic", [plan.u1[j], plan.u2[j]]
        p.rp = orbit.rp
        model = batman.TransitModel(p, t_bmjd)
        f_old = model.light_curve(p)
        p.rp = np.sqrt(depth_new)
        out[:, j] = model.light_curve(p) / f_old
    return out


def _subarray_cut(path: Path, hdu: str, header: fits.Header) -> np.ndarray:
    """Cut a full-frame or matching reference array to the science subarray (plain SUBSTRT difference, as jwst)."""
    with fits.open(path) as h:
        ref = h[hdu].data
        ref_head = h[0].header
    y0 = header["SUBSTRT2"] - ref_head.get("SUBSTRT2", 1)
    x0 = header["SUBSTRT1"] - ref_head.get("SUBSTRT1", 1)
    ny, nx = header["SUBSIZE2"], header["SUBSIZE1"]
    cut = ref[..., y0 : y0 + ny, x0 : x0 + nx]
    if y0 < 0 or x0 < 0 or cut.shape[-2:] != (ny, nx):
        raise ValueError(f"{path}[{hdu}] does not cover the subarray: start ({y0}, {x0}), cut {cut.shape}")
    return np.array(cut, dtype=np.float64) if hdu != "DQ" else np.array(cut, dtype=np.uint32)


def linearity_coeffs(path: Path, header: fits.Header) -> tuple[np.ndarray, int]:
    """Return linearity coefficients [ncoeff, ny, nx] and the count of identity pixels.

    NaN, zero-slope and NO_LIN_CORR pixels get stcal's identity polynomial, as the jwst step gives them.
    """
    c = _subarray_cut(path, "COEFFS", header)
    dq = _subarray_cut(path, "DQ", header)
    bad = np.any(~np.isfinite(c), axis=0) | (c[1] == 0) | ((dq & NO_LIN_CORR) > 0)
    c[:, bad] = 0.0
    c[1, bad] = 1.0
    return c, int(bad.sum())


def _poly(c: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Value and derivative of sum_k c_k x^k (Horner); c is [ncoeff, ...] broadcast against x."""
    val = np.broadcast_to(c[-1], x.shape).astype(np.float64)
    der = np.zeros_like(val)
    for ck in c[-2::-1]:
        der = der * x + val
        val = val * x + ck
    return val, der


def invert_linearity(c: np.ndarray, target: np.ndarray, start: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Solve poly(x) = target for x by Newton's method from ``start``, and say which pixels converged.

    Some pixels flagged NONLINEAR in the linearity file have a polynomial that is not monotonic over their ramp;
    jwst applies it anyway. Where Newton's method does not converge to a point of positive slope, the pixel is
    marked so the caller leaves it unchanged and counts it.

    Parameters
    ----------
    c : np.ndarray [ncoeff, ...]
        Linearity coefficients broadcast against ``target``.
    target : np.ndarray [nint, ngroup, nrow]
        Linearized DN.
    start : np.ndarray [nint, ngroup, nrow]
        Starting raw DN above bias.

    Returns
    -------
    np.ndarray [nint, ngroup, nrow]
        Raw DN above bias whose linearized value is ``target``.
    np.ndarray [nrow] bool
        True where every integration and group converged.
    """
    x = start.copy()
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        for _ in range(NEWTON_ITERS):
            val, der = _poly(c, x)
            x -= (val - target) / der
        val, der = _poly(c, x)
        good = np.isfinite(x) & (np.abs(val - target) <= NEWTON_TOL_DN) & (der > 0)
    return x, good.all(axis=(0, 1))


def trace_rows(raw: np.ndarray, columns: np.ndarray, xd: tuple[int, int]) -> np.ndarray:
    """Trace centre row of each injected column, found as Eureka! Stage 1 finds it, inside rows xd[0]..xd[1]-1.

    The brightest row of the median last-minus-first-group image, smoothed along columns, then median-filtered
    along columns. raw is [nint, ngroup, row, column] with the dispersion along the last axis.
    """
    cds = np.median(raw[:, -1].astype(np.int32) - raw[:, 0].astype(np.int32), axis=0).astype(np.float64)
    smooth = median_filter(cds[xd[0] : xd[1]], size=(1, TRACE_SMOOTH))
    centre = medfilt(np.argmax(smooth, axis=0).astype(np.float64), kernel_size=TRACE_SMOOTH).astype(np.int64)
    return xd[0] + centre[columns]


def _subset(plan: ColumnPlan, keep: np.ndarray) -> ColumnPlan:
    return ColumnPlan(*(v[keep] for v in (plan.columns, plan.wave_um, plan.delta_depth, plan.u1, plan.u2)))


def place_columns(
    plan: ColumnPlan, det: str, mode: Mode, raw: np.ndarray, xd: tuple[int, int], rows: dict[int, int] | None
) -> tuple[ColumnPlan, np.ndarray]:
    """Drop the reference columns, and the columns with no trace row; return the plan and each column's trace row.

    rows maps a column to its trace row (a trace table); None finds the rows in raw ([nint, ngroup, row, column],
    dispersion along the last axis) with trace_rows.
    """
    nx = raw.shape[-1]
    if mode.dispaxis == 1 and nx == FULL_WIDTH:
        keep = (plan.columns >= REF_EDGE) & (plan.columns < nx - REF_EDGE)
        LOG.info("%s: %d reference columns not injected", det, int(keep.size - keep.sum()))
        plan = _subset(plan, keep)
    if rows is None:
        return plan, trace_rows(raw, plan.columns, xd)
    on = np.isin(plan.columns, list(rows))
    LOG.info("%s: %d columns with a wavelength have no trace row; not injected", det, int(on.size - on.sum()))
    plan = _subset(plan, on)
    return plan, np.array([rows[c] for c in plan.columns], dtype=np.int64)


def pixel_masks(
    columns: np.ndarray, rows: np.ndarray, others: dict[int, list[int]], ny: int, xd: tuple[int, int], mode: Mode
) -> tuple[np.ndarray, np.ndarray]:
    """Injected and reference rows of each entry (one column of one trace).

    An entry injects the rows inside xd[0]..xd[1]-1 (no reference pixel) within mode.inject_half_rows of its
    centre that are nearer to it than to any other trace centre of the same column (the other entries and
    ``others``, column -> rows of traces not injected). Its reference rows lie inside xd[0]..xd[1]-1 and at least
    mode.ref_min_offset_rows from every centre.

    Returns
    -------
    np.ndarray [nc, ny] bool
        Injected rows.
    np.ndarray [nc, ny] bool
        Reference rows.
    """
    y = np.arange(ny)
    inj = np.zeros((columns.size, ny), dtype=bool)
    ref = np.zeros_like(inj)
    for j, (col, c0) in enumerate(zip(columns, rows, strict=True)):
        centres = np.array([*rows[columns == col], *others.get(int(col), [])], dtype=np.int64)
        nearest = np.abs(y[:, None] - centres[None, :]).min(axis=1)
        inside = (y >= xd[0]) & (y < xd[1])
        inj[j] = (np.abs(y - c0) <= mode.inject_half_rows) & (np.abs(y - c0) <= nearest) & inside
        ref[j] = (nearest >= mode.ref_min_offset_rows) & inside
        if ref[j].sum() < REF_MIN_ROWS:
            raise ValueError(f"column {col}: only {ref[j].sum()} off-trace rows for the reference level")
    return inj, ref


def inject_chunk(
    raw: np.ndarray,
    f: np.ndarray,
    columns: np.ndarray,
    masks: tuple[np.ndarray, np.ndarray],
    refs: dict[str, np.ndarray | None],
    rng: np.random.Generator,
) -> tuple[np.ndarray, dict[str, int], np.ndarray]:
    """Return the raw ramps of a block of integrations with the stellar charge multiplied by f.

    Parameters
    ----------
    raw : np.ndarray [nint, ngroup, ny, nx] uint16
        Raw ramps, dispersion along the last axis.
    f : np.ndarray [nint, nc]
        Flux ratio per integration and entry.
    columns : np.ndarray [nc]
        Column of each entry.
    masks : tuple of np.ndarray [nc, ny] bool
        Injected and reference rows of each entry (pixel_masks).
    refs : dict
        ``superbias`` [ny, nx] DN, or None where jwst has no superbias step (then the polynomial takes raw DN and
        the charge counts from the first group); ``lin`` [ncoeff, ny, nx]; ``sat`` [ny, nx] raw DN (inf where
        unchecked).
    rng : np.random.Generator
        Generator of the rounding dither.

    Returns
    -------
    np.ndarray [nint, ngroup, ny, nx] uint16
        Injected raw ramps.
    dict
        Counts: ``saturated_groups`` left unchanged, ``changed_values``.
    np.ndarray [nc, ny] bool
        Pixels left unchanged in this block because their linearity polynomial could not be inverted.
    """
    out = raw.copy()
    inj_mask, ref_mask = masks
    n_sat = n_changed = 0
    unchanged = np.zeros(inj_mask.shape, dtype=bool)
    for j, col in enumerate(columns):
        ref_rows, inj = ref_mask[j], np.flatnonzero(inj_mask[j])
        r = raw[:, :, :, col].astype(np.float64)  # [nint, ngroup, ny]
        coeff = refs["lin"][:, :, col][:, None, None, :]
        if refs["superbias"] is None:
            # jwst linearizes raw DN here (MIRI): the stellar charge is the linearized ramp's rise from its first
            # group, less the off-trace rise (background), so the ramp's slope is what is scaled.
            p = r
            lin = _poly(coeff, p)[0]
            charge = lin - lin[:, :1]
            level = np.median(charge[:, :, ref_rows], axis=2)
            target = lin[:, :, inj] + (f[:, j][:, None, None] - 1.0) * (charge[:, :, inj] - level[:, :, None])
        else:
            # Raw DN above bias, set to zero at the off-trace level of each group: the superbias leaves a per-group
            # offset (the refpix and 1/f level) that would put the linearity polynomial at the wrong charge.
            p = r - refs["superbias"][:, col]
            p -= np.median(p[:, :, ref_rows], axis=2)[:, :, None]
            lin = _poly(coeff, p)[0]
            level = np.median(lin[:, :, ref_rows], axis=2)  # [nint, ngroup]: background left after the offset
            target = lin[:, :, inj] + (f[:, j][:, None, None] - 1.0) * (lin[:, :, inj] - level[:, :, None])
        p_old, l_old = p[:, :, inj], lin[:, :, inj]
        c_inj = coeff[..., inj]
        with np.errstate(divide="ignore", invalid="ignore"):
            start = p_old + (target - l_old) / _poly(c_inj, p_old)[1]
        p_new, ok = invert_linearity(c_inj, target, start)
        p_new = np.where(ok, p_new, p_old)
        unchanged[j, inj] = np.logical_not(ok)
        # A group at or past saturation is not used by the ramp fit; it and the later groups keep their values.
        sat = np.maximum.accumulate(r[:, :, inj] >= refs["sat"][inj, col], axis=1)
        new = np.floor(r[:, :, inj] + (p_new - p_old) + rng.random(p_new.shape))
        new = np.where(sat, r[:, :, inj], new)
        if not np.isfinite(new).all() or new.max() > DN_MAX or new.min() < 0:
            raise ValueError(f"column {col}: injected raw value {new.max():.0f} or {new.min():.0f} leaves 0..{DN_MAX}")
        out[:, :, inj, col] = new.astype(np.uint16)
        n_sat += int(sat.sum())
        n_changed += int((out[:, :, inj, col] != raw[:, :, inj, col]).sum())
    return out, {"saturated_groups": n_sat, "changed_values": n_changed}, unchanged


def check_header(head: fits.Header, nint: int) -> Mode:
    """Return the mode of a file, or refuse one this tool does not model."""
    if head.get("EXP_TYPE") not in MODES:
        raise ValueError(f"EXP_TYPE {head.get('EXP_TYPE')} is not one of {sorted(MODES)}")
    if head["INTEND"] - head["INTSTART"] + 1 != nint:
        raise ValueError(f"INTSTART {head['INTSTART']}..INTEND {head['INTEND']} does not match {nint} integrations")
    return MODES[head["EXP_TYPE"]]


def read_trace_rows(path: Path, detectors: list[str]) -> tuple[dict[str, dict[int, int]], dict[int, list[int]]]:
    """Read a trace table: column ``x``, then one column of rows per trace, empty or NaN off the array.

    Returns the row of each column of each injected detector, and for each column the rows of the traces that
    are not injected.
    """
    with path.open() as fh:
        table = list(csv.DictReader(fh))
    names = [n for n in table[0] if n != "x"]
    missing = [d for d in detectors if d not in names]
    if missing:
        raise ValueError(f"{path} has trace columns {names}; it lacks {missing}")
    mine: dict[str, dict[int, int]] = {d: {} for d in detectors}
    others: dict[int, list[int]] = {}
    for r in table:
        x = int(r["x"])
        for n in names:
            v = float(r[n] or "nan")
            if not np.isfinite(v):
                continue
            if n in mine:
                mine[n][x] = round(v)
            else:
                others.setdefault(x, []).append(round(v))
    return mine, others


def main() -> None:  # size-limit-ok: one ordered read, plan, inject and write
    """Parse the arguments, inject, and write the new uncal file and a CSV of the injected columns."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("uncal", type=Path)
    ap.add_argument("out", type=Path)
    for name in ("depth-table", "ld-table", "orbit", "linearity", "saturation"):
        ap.add_argument(f"--{name}", type=Path, required=True)
    ap.add_argument("--superbias", type=Path, help="required unless the mode has no superbias step (MIRI)")
    ap.add_argument("--specdata", type=Path, nargs="+", required=True, help="one Stage 3 SpecData per detector")
    ap.add_argument("--detector", nargs="+", required=True, help="orbit.json detectors, one per --specdata")
    ap.add_argument("--period", type=float, required=True, help="orbital period, days")
    ap.add_argument("--seed", type=int, required=True, help="seed of the rounding dither")
    ap.add_argument("--xd-window", type=int, nargs=2, help="cross-dispersion rows of the trace search and reference")
    ap.add_argument("--trace-rows", type=Path, help="trace table (read_trace_rows) instead of the trace search")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    if a.out.exists():
        raise FileExistsError(f"{a.out} exists; remove it or name another output")
    if len(a.specdata) != len(a.detector) or (len(a.detector) > 1 and a.trace_rows is None):
        raise ValueError("give one --specdata per --detector, and --trace-rows when there is more than one")

    with fits.open(a.uncal) as h:
        head = h[0].header
        nint = h["SCI"].data.shape[0]
        mode = check_header(head, nint)
        # jwst stores the BJD_TDB columns as BJD - 2400000.5, the BMJD_TDB of the driver's orbit.json.
        t_mid = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        numbers = np.asarray(h["INT_TIMES"].data["integration_number"])
        has_zero = ZERO_FRAME_HDU in h
    if mode.superbias == (a.superbias is None):
        raise ValueError(f"{head['EXP_TYPE']}: --superbias is {'required' if mode.superbias else 'not used'}")
    want = np.arange(head["INTSTART"], head["INTEND"] + 1)
    idx = np.searchsorted(numbers, want)
    if np.any(idx >= numbers.size) or np.any(numbers[np.clip(idx, 0, numbers.size - 1)] != want):
        raise ValueError(f"INT_TIMES lacks some of integrations {want[0]}..{want[-1]}")
    t_mid = t_mid[idx]

    def oriented(x: np.ndarray) -> np.ndarray:  # dispersion along the last axis
        return np.swapaxes(x, -1, -2) if mode.dispaxis == 2 else x

    lin, n_identity = linearity_coeffs(a.linearity, head)
    sat = _subarray_cut(a.saturation, "SCI", head)
    sat[(_subarray_cut(a.saturation, "DQ", head) & NO_SAT_CHECK) > 0] = np.inf
    sat[np.logical_not(np.isfinite(sat))] = np.inf
    bias = None if a.superbias is None else _subarray_cut(a.superbias, "SCI", head)
    if bias is not None:
        bias[np.logical_not(np.isfinite(bias))] = 0.0  # as jwst's superbias step does (superbias/bias_sub.py)
        bias = oriented(bias)
    refs = {"superbias": bias, "lin": oriented(lin), "sat": oriented(sat)}
    ny, nx = refs["sat"].shape
    xd = (a.xd_window[0], a.xd_window[1]) if a.xd_window else (0, ny)
    if not 0 <= xd[0] < xd[1] <= ny:
        raise ValueError(f"--xd-window {xd} is not inside the {ny} cross-dispersion rows")
    found, others = read_trace_rows(a.trace_rows, a.detector) if a.trace_rows else (None, {})

    rng = np.random.default_rng(a.seed)
    tmp = a.out.with_name(a.out.name + ".partial")
    shutil.copyfile(a.uncal, tmp)
    counts = {"saturated_groups": 0, "changed_values": 0}
    with fits.open(tmp, mode="update") as h:
        sci = oriented(h["SCI"].data)  # a view: writing it writes the file's array
        # With one frame per group the zero frame is the first group's read and is copied from it; with several,
        # it is a read of its own, injected as one more group before the first.
        zero = oriented(h[ZERO_FRAME_HDU].data) if has_zero and head["NFRAMES"] != 1 else None
        plans, rows, fs = [], [], []
        for det, spec in zip(a.detector, a.specdata, strict=True):
            plan, n_outside = column_plan(a.depth_table, a.ld_table, spec, nx)
            plan, r = place_columns(plan, det, mode, sci, xd, None if found is None else found[det])
            orbit = read_orbit(a.orbit, det, a.period)
            phase_d = (t_mid - orbit.t0_bmjd + 0.5 * orbit.period_d) % orbit.period_d - 0.5 * orbit.period_d
            LOG.info("%s: %d columns (%d with a wavelength outside every limb-darkening bin); integrations %.4f to "
                     "%.4f d from mid-transit", det, plan.columns.size, n_outside, phase_d.min(), phase_d.max())
            plans.append(plan)
            rows.append(r)
            fs.append(flux_ratio(t_mid, orbit, plan))
        allp = ColumnPlan(*(np.concatenate([getattr(p, k) for p in plans])
                            for k in ("columns", "wave_um", "delta_depth", "u1", "u2")))
        trace, f = np.concatenate(rows), np.concatenate(fs, axis=1)
        masks = pixel_masks(allp.columns, trace, others, ny, xd, mode)
        unchanged = np.zeros(masks[0].shape, dtype=bool)
        for i0 in range(0, nint, CHUNK_INTS):
            block = slice(i0, min(i0 + CHUNK_INTS, nint))
            ramps = sci[block] if zero is None else np.concatenate([zero[block][:, None], sci[block]], axis=1)
            new, c, u = inject_chunk(ramps, f[block], allp.columns, masks, refs, rng)
            unchanged |= u
            if zero is None:
                sci[block] = new
            else:
                zero[block], sci[block] = new[:, 0], new[:, 1:]
            counts = {k: counts[k] + c[k] for k in counts}
        if has_zero and zero is None:
            h[ZERO_FRAME_HDU].data[:] = h["SCI"].data[:, 0]
        h["SCI"].header["INJSEED"] = (a.seed, "seed of the injection rounding dither")
    tmp.rename(a.out)

    table = a.out.with_name(a.out.name.removesuffix(".fits") + "_injected_columns.csv")
    dets = [d for d, p in zip(a.detector, plans, strict=True) for _ in p.columns]
    with table.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["detector", "column", "trace_row", "wave_um", "delta_depth_ppm", "u1", "u2", "f_min", "f_max",
                    "injected_rows", "unchanged_pixels"])
        for j in range(allp.columns.size):
            w.writerow([dets[j], allp.columns[j], trace[j], f"{allp.wave_um[j]:.6f}",
                        f"{allp.delta_depth[j] / PPM:.4f}", f"{allp.u1[j]:.6f}", f"{allp.u2[j]:.6f}",
                        f"{f[:, j].min():.9f}", f"{f[:, j].max():.9f}", int(masks[0][j].sum()),
                        int(unchanged[j].sum())])
    LOG.info(
        "injected %d entries; trace rows %d..%d; %d linearity-identity pixels; %d pixels left unchanged "
        "(polynomial not invertible) in %d entries; %d saturated groups kept; %d raw values changed; wrote %s and %s",
        allp.columns.size, trace.min(), trace.max(), n_identity, int(unchanged.sum()),
        int(unchanged.any(axis=1).sum()), counts["saturated_groups"], counts["changed_values"], a.out, table,
    )


if __name__ == "__main__":
    main()
