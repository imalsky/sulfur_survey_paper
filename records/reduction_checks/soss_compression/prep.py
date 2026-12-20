"""Inputs of the step-by-step test: the injected flux ratio per column and the two white light curves.

usage: prep.py UNCAL INJECTED_COLUMNS_CSV ORBIT_JSON FIRSTPASS_SPECTRA WHITE_LC FIRST_INT OUT_DIR

Writes OUT_DIR/f_<order>.npz (columns, delta_depth, f [nint, nc]) and ts_orig.npy, ts_inj.npy: the production
first-pass white light curve of the segment's integrations, and that curve times the order-1 white flux ratio of the
injection (columns weighted by their first-pass flux), as the injected copy's own first pass would give it.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/raw_injection")
from inject_uncal import PPM, ColumnPlan, flux_ratio, read_orbit  # noqa: E402

PERIOD = 4.0552941


def main() -> None:
    uncal, cols_csv, orbit, spectra, white, first, out = sys.argv[1:8]
    out = Path(out)
    head = fits.getheader(uncal)
    with fits.open(uncal) as h:
        t = np.asarray(h["INT_TIMES"].data["int_mid_BJD_TDB"], float)
        num = np.asarray(h["INT_TIMES"].data["integration_number"])
    t = t[np.searchsorted(num, np.arange(head["INTSTART"], head["INTEND"] + 1))]
    rows = list(csv.DictReader(open(cols_csv)))
    fo = {}
    for det in ("order1", "order2"):
        r = [x for x in rows if x["detector"] == det]
        plan = ColumnPlan(
            np.array([int(x["column"]) for x in r]),
            np.array([float(x["wave_um"]) for x in r]),
            np.array([float(x["delta_depth_ppm"]) for x in r]) * PPM,
            np.array([float(x["u1"]) for x in r]),
            np.array([float(x["u2"]) for x in r]),
        )
        f = flux_ratio(t, read_orbit(Path(orbit), det, PERIOD), plan)
        np.savez(out / f"f_{det}.npz", columns=plan.columns, delta_depth=plan.delta_depth, wave=plan.wave_um, f=f, t=t)
        fo[det] = (plan.columns, f)
    flux = np.asarray(fits.getdata(spectra, "Flux O1"), float)  # [nint_visit, ncol]
    i0, n = int(first), t.size
    fbase = np.nanmedian(flux[:200], axis=0)
    ratio = np.ones((n, flux.shape[1]))
    c, f = fo["order1"]
    ratio[:, c] = f
    w = np.where(np.isfinite(fbase), fbase, 0.0)
    wr = (ratio * w).sum(axis=1) / w.sum()
    ts = np.load(white)[i0 : i0 + n]
    np.save(out / "ts_orig.npy", ts)
    np.save(out / "ts_inj.npy", ts * wr)
    print(
        f"{n} integrations from {i0}; white flux ratio of the injection: min {wr.min():.7f} "
        f"(white depth change {(1 - wr.min()) / PPM:.1f} ppm at the deepest point)"
    )


if __name__ == "__main__":
    main()
