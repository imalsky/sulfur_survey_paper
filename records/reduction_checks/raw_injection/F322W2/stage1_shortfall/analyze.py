"""Recovered over intended injected change after each dumped Stage 1 step (run_steps.py), in-transit integrations.

usage: analyze.py WORK [VARIANT]   (VARIANT against orig; default inj)
Per step: group-level ratio per group (sum(inj - orig) / sum((f - 1)(orig - off-trace level))), the ratio of
uniform-weight OLS slopes over the groups, and, for the rate products, the ratio of rates (stage1_check compare).
"""

import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
from inject_uncal import MODES, PPM, ColumnPlan, flux_ratio, pixel_masks, read_orbit  # noqa: E402

W = Path(sys.argv[1])
VAR = sys.argv[2] if len(sys.argv) > 2 else "inj"
MASK = len(sys.argv) > 3 and sys.argv[3] == "mask"
SEG = "jw01274002001_04103_00001-seg009_nrcalong_uncal"
uncal = W / "orig/uncal" / f"{SEG}.fits"
head = fits.getheader(uncal)
mode = MODES[head["EXP_TYPE"]]
with fits.open(uncal) as h:
    t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
    num = np.asarray(h["INT_TIMES"].data["integration_number"])
t = t[np.searchsorted(num, np.arange(head["INTSTART"], head["INTEND"] + 1))]
with (W / "inj/uncal" / f"{SEG}_injected_columns.csv").open() as fh:
    rows = list(csv.DictReader(fh))
col = np.array([int(r["column"]) for r in rows])
trace = np.array([int(r["trace_row"]) for r in rows])
plan = ColumnPlan(col, *(np.array([float(r[n]) for r in rows]) for n in ("wave_um", "delta_depth_ppm", "u1", "u2")))
plan = ColumnPlan(plan.columns, plan.wave_um, plan.delta_depth * PPM, plan.u1, plan.u2)
f = flux_ratio(t, read_orbit(W / "inputs/orbit.json", "nrcalong", 3.52474859), plan)  # [nint, nc]
use = np.abs(f - 1).max(axis=1) > 0.5 * np.abs(f - 1).max()
inj, ref = pixel_masks(col, trace, {}, 64, (5, 64), mode)
fu = f[use]  # [nu, nc]
_r0 = np.load(W / "orig/dump/09_ramp_fit_sci.npy")[use]
_r1 = np.load(W / VAR / "dump/09_ramp_fit_sci.npy")[use]
GOOD = np.isfinite(_r0) & np.isfinite(_r1)  # [nu, ny, nx]: pixels with a rate in both
print(
    "pixels without a rate on the injected rows:",
    int(sum(np.logical_not(GOOD[:, inj[j], c]).sum() for j, c in enumerate(col))),
    flush=True,
)


def ratio(o: np.ndarray, i: np.ndarray) -> float:
    """o, i: [nu, ny, nx] in-transit images. Summed recovered over intended on the injected pixels."""
    got = want = 0.0
    for j, c in enumerate(col):
        a0, a1 = o[:, :, c].astype(np.float64), i[:, :, c].astype(np.float64)
        if MASK:
            a0, a1 = np.where(GOOD[:, :, c], a0, np.nan), np.where(GOOD[:, :, c], a1, np.nan)
        level = np.nanmedian(a0[:, ref[j]], axis=1)
        got += np.nansum(a1[:, inj[j]] - a0[:, inj[j]])
        want += np.sum((fu[:, j] - 1) * np.nansum(a0[:, inj[j]] - level[:, None], axis=1))
    return got / want


def offtrace(o: np.ndarray) -> float:
    """Median over entries and integrations of the off-trace level of o [nu, ny, nx]."""
    return float(np.median([np.median(o[:, ref[j], col[j]]) for j in range(0, col.size, 50)]))


names = sorted({p.name.rsplit("_", 1)[0] for p in (W / VAR / "dump").glob("*_sci.npy")})
for name in names:
    o = np.load(W / "orig/dump" / f"{name}_sci.npy", mmap_mode="r")
    i = np.load(W / VAR / "dump" / f"{name}_sci.npy", mmap_mode="r")
    if o.ndim == 2:  # gain_scale of the integration-averaged rate
        continue
    o, i = np.asarray(o[use]), np.asarray(i[use])
    if o.ndim == 4:
        ng = o.shape[1]
        per_group = [ratio(o[:, g], i[:, g]) for g in range(ng)]
        tt = np.arange(ng) - (ng - 1) / 2
        so = np.tensordot(o.astype(np.float64), tt, axes=([1], [0])) / np.sum(tt**2)
        si = np.tensordot(i.astype(np.float64), tt, axes=([1], [0])) / np.sum(tt**2)
        lv = [offtrace(o[:, g]) for g in range(ng)]
        print(
            f"{name}: per group {' '.join(f'{r:.6f}' for r in per_group)}; uniform OLS slope {ratio(so, si):.6f}; "
            f"last-first {ratio(o[:, -1] - o[:, 0], i[:, -1] - i[:, 0]):.6f}; off-trace level by group "
            f"{' '.join(f'{x:.1f}' for x in lv)}",
            flush=True,
        )
    else:
        print(f"{name}: rate ratio {ratio(o, i):.6f}; off-trace level {offtrace(o):.3f}", flush=True)
