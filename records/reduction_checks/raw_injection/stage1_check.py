"""Stage 1 check of inject_uncal.py on a cut segment of any mode: placeholder inputs, then rates against intent.

usage:
  stage1_check.py inputs OUT_DIR X0 X1 DETS T0_BMJD A_RS INC RP
      write OUT_DIR/specdata.h5 (columns X0..X1-1), ld.csv (one band), flat_1pct.csv and orbit.json (DETS, comma
      separated, one orbit each)
  stage1_check.py compare ORIG_RATEINTS INJ_RATEINTS UNCAL COLUMNS_CSV ORBIT PERIOD XD0 XD1 [TRACE_CSV]

compare rebuilds each entry's flux ratio f and injected and reference rows as inject_uncal.py does, and prints,
over the in-transit integrations, the recovered over intended rate change on the trace: sum(rate_inj - rate_orig)
over the injected rows against (f - 1) sum(rate_orig - reference level). It also prints the largest rate change
off the injected pixels and the data-quality values that differ.
"""

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
from astropy.io import fits
from inject_uncal import MODES, PPM, ColumnPlan, flux_ratio, pixel_masks, read_orbit, read_trace_rows

FLAT_PPM = 10000.0  # the 1 % proof of the G395 tool
WAVE_LO_UM, WAVE_HI_UM = 0.5, 30.0  # placeholder wavelengths span every mode
U1, U2 = 0.1, 0.2  # placeholder quadratic limb darkening
IN_TRANSIT = 0.5  # integrations with |f - 1| above this fraction of the largest are compared


def inputs(a: list[str]) -> None:
    """Write placeholder inputs for a flat 1 % change: the check needs no real wavelength or limb darkening."""
    out, x0, x1, det = Path(a[0]), int(a[1]), int(a[2]), a[3]
    t0, a_rs, inc, rp = (float(v) for v in a[4:8])
    out.mkdir(parents=True, exist_ok=True)
    x = np.arange(x0, x1)
    with h5py.File(out / "specdata.h5", "w") as f:
        f["x"] = x
        f["wave_1d"] = np.linspace(1.0, 2.0, x.size)
    (out / "ld.csv").write_text(f"wave_lo_um,wave_hi_um,u1,u2\n{WAVE_LO_UM},{WAVE_HI_UM},{U1},{U2}\n")
    (out / "flat_1pct.csv").write_text(f"wave_um,delta_depth_ppm\n{WAVE_LO_UM},{FLAT_PPM}\n{WAVE_HI_UM},{FLAT_PPM}\n")
    orbit = {"detectors": {d: {"t0_bmjd": t0, "a_rs": a_rs, "inc": inc, "rp": rp} for d in det.split(",")}}
    (out / "orbit.json").write_text(json.dumps(orbit))


def compare(a: list[str]) -> None:
    """Print recovered over intended rate change per detector, and what changed off the injected pixels."""
    orig_path, inj_path, uncal, cols_csv, orbit_path = (Path(v) for v in a[:5])
    period, xd = float(a[5]), (int(a[6]), int(a[7]))
    head = fits.getheader(uncal)
    mode = MODES[head["EXP_TYPE"]]
    with fits.open(uncal) as h:
        t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], dtype=np.float64)
        num = np.asarray(h["INT_TIMES"].data["integration_number"])
    t = t[np.searchsorted(num, np.arange(head["INTSTART"], head["INTEND"] + 1))]

    def rates(path: Path) -> tuple[np.ndarray, np.ndarray]:
        with fits.open(path) as h:
            s, dq = h["SCI"].data.astype(np.float64), h["DQ"].data
        return (np.swapaxes(s, 1, 2), np.swapaxes(dq, 1, 2)) if mode.dispaxis == 2 else (s, dq)

    s0, dq0 = rates(orig_path)
    s1, dq1 = rates(inj_path)
    with cols_csv.open() as fh:
        rows = list(csv.DictReader(fh))
    dets = np.array([r["detector"] for r in rows])
    col = np.array([int(r["column"]) for r in rows])
    trace = np.array([int(r["trace_row"]) for r in rows])
    others = read_trace_rows(Path(a[8]), sorted(set(dets)))[1] if len(a) > 8 else {}
    inj, ref = pixel_masks(col, trace, others, s0.shape[1], xd, mode)
    touched = np.zeros(s0.shape[1:], dtype=bool)
    for det in sorted(set(dets)):
        k = np.flatnonzero(dets == det)
        plan = ColumnPlan(col[k], *(np.array([float(rows[i][n]) for i in k]) for n in ("wave_um", "delta_depth_ppm",
                                                                                         "u1", "u2")))
        plan = ColumnPlan(plan.columns, plan.wave_um, plan.delta_depth * PPM, plan.u1, plan.u2)
        f = flux_ratio(t, read_orbit(orbit_path, det, period), plan)  # [nint, nc]
        use = np.abs(f - 1).max(axis=1) > IN_TRANSIT * np.abs(f - 1).max()
        u0, u1 = s0[use], s1[use]
        got, want, flux = [], [], []
        for j, i in enumerate(k):
            c = col[i]
            touched[inj[i], c] = True
            a0, a1 = u0[:, :, c], u1[:, :, c]  # [nuse, ny]
            level = np.nanmedian(a0[:, ref[i]], axis=1)
            d = np.nansum(a1[:, inj[i]] - a0[:, inj[i]], axis=1)
            star = np.nansum(a0[:, inj[i]] - level[:, None], axis=1)
            got.append(d.sum())
            want.append(np.sum((f[use, j] - 1) * star))
            flux.append(star.sum())
        got_a, want_a = np.array(got), np.array(want)
        ok = want_a != 0  # an entry whose injected pixels are all NaN in the rates has no intended change
        ratio = got_a[ok] / want_a[ok]
        w = np.array(flux)[ok] / np.sum(np.array(flux)[ok])
        print(f"{det}: {k.size} entries ({k.size - ok.sum()} with no finite rate), {use.sum()} in-transit "
              f"integrations, f-1 {np.min(f[use] - 1):.6g} to {np.max(f[use] - 1):.6g}; recovered over intended: "
              f"summed {got_a.sum() / want_a.sum():.6f}, flux-weighted mean {np.sum(w * ratio):.6f}, median "
              f"{np.median(ratio):.6f}, scatter {np.std(ratio, ddof=1):.4f}")
    off = np.logical_not(touched)
    both = np.isfinite(s0) & np.isfinite(s1)
    print(f"off the injected pixels: largest |rate change| {np.nanmax(np.abs(s1 - s0)[:, off]):.3g} DN/s; "
          f"rates turned NaN or finite {int((np.isfinite(s0) != np.isfinite(s1)).sum())}; "
          f"DQ values that differ {int((dq0 != dq1).sum())} ({int((dq0 != dq1)[:, off].sum())} off the trace); "
          f"finite pairs {int(both.sum())}")


def main() -> None:
    """Dispatch the two commands."""
    a = sys.argv[1:]
    if len(a) == 9 and a[0] == "inputs":
        inputs(a[1:])
    elif len(a) in (9, 10) and a[0] == "compare":
        compare(a[1:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
