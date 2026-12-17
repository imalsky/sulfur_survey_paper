"""Inject a known change of transit depth into the stellar charge of one JWST NIRSpec BOTS uncal file.

The real transit stays in the data. Each integration's stellar charge on the trace is multiplied by
f = F(rp^2 + delta) / F(rp^2), the ratio of two batman transit models that differ only in depth, so the
recovered spectrum of the injected file minus that of the original is the injected change. Only the
charge above the off-trace level of each column and group is changed: bias, background, reference pixels,
read noise in the background rows, cosmic rays outside the trace window and every other HDU are left as
they are. The change is made in linearized DN with the CRDS linearity polynomial and converted back to raw
DN, then rounded stochastically so a change below one DN is kept on average.

usage:
  inject_uncal.py UNCAL OUT --depth-table CSV --ld-table CSV --specdata H5 --orbit JSON --detector DET
                  --period DAYS --superbias FITS --linearity FITS --saturation FITS --seed N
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
# Rows injected on each side of the trace centre. The driver's Stage 1 masks rows c-8..c+7 from the group-level
# background (Eureka! expand_mask 8) and Stage 3 takes background beyond 8 rows and extracts within 4: six rows
# keeps every injected pixel out of both background regions even if their trace centre is one row from ours.
INJECT_HALF_ROWS = 6
# Off-trace rows that set the per-column, per-group reference level: beyond the Stage 3 background half-width (8).
REF_MIN_OFFSET_ROWS = 9
REF_MIN_ROWS = 4  # fewest off-trace rows per column accepted for the reference level
TRACE_SMOOTH = 11  # columns: Eureka! Stage 1 trace finder window (window_len in the driver's S1 template)
NEWTON_ITERS = 6
NEWTON_TOL_DN = 1e-6  # largest accepted round-trip error of the inverted linearity polynomial
CHUNK_INTS = 100  # integrations processed at once, to bound memory
NO_LIN_CORR = 2**20  # jwst DQ bit: no linearity correction available
NO_SAT_CHECK = 2**21  # jwst DQ bit: no saturation check available
ZERO_FRAME_HDU = "ZEROFRAME"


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


def trace_rows(raw: np.ndarray, plan: ColumnPlan) -> np.ndarray:
    """Trace centre row of each injected column, found as Eureka! Stage 1 finds it.

    The brightest row of the median last-minus-first-group image, smoothed along columns, then median-filtered
    along columns.
    """
    cds = np.median(raw[:, -1].astype(np.int32) - raw[:, 0].astype(np.int32), axis=0).astype(np.float64)
    smooth = median_filter(cds, size=(1, TRACE_SMOOTH))
    centre = medfilt(np.argmax(smooth, axis=0).astype(np.float64), kernel_size=TRACE_SMOOTH).astype(np.int64)
    return centre[plan.columns]


def inject_chunk(
    raw: np.ndarray,
    f: np.ndarray,
    rows: np.ndarray,
    plan: ColumnPlan,
    refs: dict[str, np.ndarray],
    rng: np.random.Generator,
) -> tuple[np.ndarray, dict[str, int]]:
    """Return the raw ramps of a block of integrations with the stellar charge multiplied by f.

    Parameters
    ----------
    raw : np.ndarray [nint, ngroup, ny, nx] uint16
        Raw ramps.
    f : np.ndarray [nint, nc]
        Flux ratio per integration and injected column.
    rows : np.ndarray [nc]
        Trace centre row of each injected column.
    plan : ColumnPlan
        Injected columns.
    refs : dict
        ``superbias`` [ny, nx] DN, ``lin`` [ncoeff, ny, nx], ``sat`` [ny, nx] raw DN (inf where unchecked).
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
    ny = raw.shape[2]
    y = np.arange(ny)
    n_sat = n_changed = 0
    unchanged = np.zeros((plan.columns.size, ny), dtype=bool)
    for j, (col, c0) in enumerate(zip(plan.columns, rows, strict=True)):
        ref_rows = np.abs(y - c0) >= REF_MIN_OFFSET_ROWS
        inj = slice(max(c0 - INJECT_HALF_ROWS, 0), min(c0 + INJECT_HALF_ROWS + 1, ny))
        if ref_rows.sum() < REF_MIN_ROWS:
            raise ValueError(f"column {col}: only {ref_rows.sum()} off-trace rows for the reference level")
        r = raw[:, :, :, col].astype(np.float64)  # [nint, ngroup, ny]
        # Raw DN above bias, set to zero at the off-trace level of each group: the superbias leaves a per-group
        # offset (the refpix and 1/f level) that would put the linearity polynomial at the wrong charge.
        p = r - refs["superbias"][:, col]
        p -= np.median(p[:, :, ref_rows], axis=2)[:, :, None]
        coeff = refs["lin"][:, :, col][:, None, None, :]
        lin = _poly(coeff, p)[0]
        level = np.median(lin[:, :, ref_rows], axis=2)  # [nint, ngroup]: background left after the offset
        p_old, l_old = p[:, :, inj], lin[:, :, inj]
        target = l_old + (f[:, j][:, None, None] - 1.0) * (l_old - level[:, :, None])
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
        if new.max() > DN_MAX or new.min() < 0:
            raise ValueError(f"column {col}: injected raw value {new.max():.0f} or {new.min():.0f} leaves 0..{DN_MAX}")
        out[:, :, inj, col] = new.astype(np.uint16)
        n_sat += int(sat.sum())
        n_changed += int((out[:, :, inj, col] != raw[:, :, inj, col]).sum())
    return out, {"saturated_groups": n_sat, "changed_values": n_changed}, unchanged


def check_header(head: fits.Header, nint: int) -> None:
    """Refuse a file this tool does not model: not NIRSpec BOTS, or a group made of more than one frame."""
    if head.get("EXP_TYPE") != "NRS_BRIGHTOBJ":
        raise ValueError(f"EXP_TYPE {head.get('EXP_TYPE')} is not NRS_BRIGHTOBJ")
    if head["INTEND"] - head["INTSTART"] + 1 != nint:
        raise ValueError(f"INTSTART {head['INTSTART']}..INTEND {head['INTEND']} does not match {nint} integrations")


def main() -> None:
    """Parse the arguments, inject, and write the new uncal file and a CSV of the injected columns."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("uncal", type=Path)
    ap.add_argument("out", type=Path)
    for name in ("depth-table", "ld-table", "specdata", "orbit", "superbias", "linearity", "saturation"):
        ap.add_argument(f"--{name}", type=Path, required=True)
    ap.add_argument("--detector", required=True)
    ap.add_argument("--period", type=float, required=True, help="orbital period, days")
    ap.add_argument("--seed", type=int, required=True, help="seed of the rounding dither")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    if a.out.exists():
        raise FileExistsError(f"{a.out} exists; remove it or name another output")

    with fits.open(a.uncal) as h:
        head = h[0].header
        nint, _, _, nx = h["SCI"].data.shape
        check_header(head, nint)
        # jwst stores the BJD_TDB columns as BJD - 2400000.5, the BMJD_TDB of the driver's orbit.json.
        t_mid = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        numbers = np.asarray(h["INT_TIMES"].data["integration_number"])
        has_zero = ZERO_FRAME_HDU in h
    want = np.arange(head["INTSTART"], head["INTEND"] + 1)
    idx = np.searchsorted(numbers, want)
    if np.any(idx >= numbers.size) or np.any(numbers[np.clip(idx, 0, numbers.size - 1)] != want):
        raise ValueError(f"INT_TIMES lacks some of integrations {want[0]}..{want[-1]}")
    t_mid = t_mid[idx]
    if head["NFRAMES"] != 1 and has_zero:
        raise ValueError(f"NFRAMES = {head['NFRAMES']} with a ZEROFRAME extension: the zero frame is not modelled")

    plan, n_outside = column_plan(a.depth_table, a.ld_table, a.specdata, nx)
    orbit = read_orbit(a.orbit, a.detector, a.period)
    phase_d = (t_mid - orbit.t0_bmjd + 0.5 * orbit.period_d) % orbit.period_d - 0.5 * orbit.period_d
    LOG.info("integrations span %.4f to %.4f d from mid-transit", phase_d.min(), phase_d.max())
    f = flux_ratio(t_mid, orbit, plan)
    lin, n_identity = linearity_coeffs(a.linearity, head)
    sat = _subarray_cut(a.saturation, "SCI", head)
    sat[(_subarray_cut(a.saturation, "DQ", head) & NO_SAT_CHECK) > 0] = np.inf
    sat[~np.isfinite(sat)] = np.inf
    refs = {"superbias": _subarray_cut(a.superbias, "SCI", head), "lin": lin, "sat": sat}

    rng = np.random.default_rng(a.seed)
    tmp = a.out.with_name(a.out.name + ".partial")
    shutil.copyfile(a.uncal, tmp)
    counts = {"saturated_groups": 0, "changed_values": 0}
    with fits.open(tmp, mode="update") as h:
        sci = h["SCI"].data
        rows = trace_rows(sci, plan)
        unchanged = np.zeros((plan.columns.size, sci.shape[2]), dtype=bool)
        for i0 in range(0, nint, CHUNK_INTS):
            block = slice(i0, min(i0 + CHUNK_INTS, nint))
            new, c, u = inject_chunk(sci[block], f[block], rows, plan, refs, rng)
            unchanged |= u
            sci[block] = new
            counts = {k: counts[k] + c[k] for k in counts}
        if has_zero:  # one frame per group: the zero frame is the first group's read
            h[ZERO_FRAME_HDU].data[:] = sci[:, 0]
        h["SCI"].header["INJSEED"] = (a.seed, "seed of the injection rounding dither")
    tmp.rename(a.out)

    table = a.out.with_name(a.out.name.removesuffix(".fits") + "_injected_columns.csv")
    with table.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            ["column", "trace_row", "wave_um", "delta_depth_ppm", "u1", "u2", "f_min", "f_max", "unchanged_pixels"]
        )
        for j in range(plan.columns.size):
            w.writerow(
                [
                    plan.columns[j],
                    rows[j],
                    f"{plan.wave_um[j]:.6f}",
                    f"{plan.delta_depth[j] / PPM:.4f}",
                    f"{plan.u1[j]:.6f}",
                    f"{plan.u2[j]:.6f}",
                    f"{f[:, j].min():.9f}",
                    f"{f[:, j].max():.9f}",
                    int(unchanged[j].sum()),
                ]
            )
    LOG.info(
        "injected %d columns (%d with a wavelength lie outside every limb-darkening bin); trace rows %d..%d; "
        "%d linearity-identity pixels; %d pixels left unchanged (polynomial not invertible) in %d columns; "
        "%d saturated groups kept; %d raw values changed; wrote %s and %s",
        plan.columns.size,
        n_outside,
        rows.min(),
        rows.max(),
        n_identity,
        int(unchanged.sum()),
        int(unchanged.any(axis=1).sum()),
        counts["saturated_groups"],
        counts["changed_values"],
        a.out,
        table,
    )


if __name__ == "__main__":
    main()
