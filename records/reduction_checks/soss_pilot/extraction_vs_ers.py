"""Depth difference due to Stages 1-3 alone: our binned light curve divided by the supreme-SPOON one, per CM24 bin.

usage: extraction_vs_ers.py ORDER
The ratio cancels the transit to first order: ratio = 1 - (d_ours - d_ers) s(t), with s the normalised transit shape.
The ratio's out-of-transit part gets a straight line in time; the depth difference is the mean drop of the
detrended ratio between second and third contact, divided by the mean of s there (from the white-fit batman model).
No fit of the transit is made. Compared with (our fitted depth - CM24 depth) per bin, after the same offset.
Writes results/extraction_vs_ers_o<order>.csv.
"""

import glob
import json
import sys
from pathlib import Path

import batman
import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = Path("/scratch/imalsky/soss_pilot")
PERIOD = 4.0552941
SECONDS_TOL_DAY = 1.0 / 86400.0


def main() -> None:
    """Estimate the extraction-only depth difference per published bin and compare it with the fitted difference."""
    order = int(sys.argv[1])
    spec = glob.glob(str(DATA / "w39b/Stage3/*/*/S3_*_SpecData.h5"))[0]
    with h5py.File(spec, "r") as f:
        k = list(f["order"][:]).index(order)
        ours, ow, t = f["optspec"][:, :, k], f["wave_1d"][:, k], np.asarray(f["time"][:], dtype=np.float64)
    with h5py.File(HERE / "published/ers_ts" / f"NIRISS_SOSS_Order{order}_Spectra.h5", "r") as f:
        ers, ew, te = f["optspec"][:], f["wave_1d"][:], np.asarray(f["time"][:], dtype=np.float64)
    dt = np.median(t - te) if abs(np.median(t - te)) < 1 else np.median(t - (te - 2400000.5))
    print(
        f"time arrays: {t.size} and {te.size} points; "
        f"median offset ours - ERS {dt * 86400:.2f} s (after any BJD/BMJD shift)"
    )
    o = json.loads((DATA / f"w39b/orbit_o{order}.json").read_text())
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0_bmjd"], PERIOD, o["rp"], o["a_rs"], o["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(np.loadtxt(DATA / f"w39b/ld/ld_cm24_o{order}_white.txt"))
    shape = (1 - batman.TransitModel(p, t).light_curve(p)) / p.rp**2
    b = o["a_rs"] * np.cos(np.radians(o["inc"]))
    half14 = (
        PERIOD / np.pi * np.arcsin(np.sqrt((1 + o["rp"]) ** 2 - b**2) / (o["a_rs"] * np.sin(np.radians(o["inc"])))) / 2
    )
    half23 = (
        PERIOD / np.pi * np.arcsin(np.sqrt((1 - o["rp"]) ** 2 - b**2) / (o["a_rs"] * np.sin(np.radians(o["inc"])))) / 2
    )
    oot = np.abs(t - p.t0) > half14
    full = np.abs(t - p.t0) < half23
    pub = pd.read_csv(HERE / "published" / f"w39b_cm24_o{order}.csv")
    fit = pd.read_csv(HERE / "spectra" / f"w39b_cm24_o{order}.csv")
    rows = []
    for lo, hi in zip(pub.wave_low, pub.wave_hig):
        a = np.nansum(ours[:, (ow >= lo) & (ow < hi)], axis=1)
        e = np.nansum(ers[:, (ew >= lo) & (ew < hi)], axis=1)
        r = a / e
        r = r / np.median(r[oot])
        c = np.polyfit(t[oot] - p.t0, r[oot], 1)
        r = r / np.polyval(c, t - p.t0)
        sig = 1.4826 * np.median(np.abs(np.diff(r) - np.median(np.diff(r)))) / np.sqrt(2)
        rows.append(
            {
                "wave_low": lo,
                "wave_hig": hi,
                "ddepth_extraction_ppm": 1e6 * (1 - np.mean(r[full])) / np.mean(shape[full]),
                "ddepth_extraction_err_ppm": 1e6 * sig * np.sqrt(1 / full.sum() + 1 / oot.sum()) / np.mean(shape[full]),
            }
        )
    x = pd.DataFrame(rows)
    x["ddepth_fit_ppm"] = fit.depth_ppm_ours.to_numpy() - fit.depth_ppm_published.to_numpy()
    x.to_csv(HERE / "results" / f"extraction_vs_ers_o{order}.csv", index=False)
    cc = np.corrcoef(x.ddepth_extraction_ppm, x.ddepth_fit_ppm)[0, 1]
    xm, fm = x.ddepth_extraction_ppm - x.ddepth_extraction_ppm.median(), x.ddepth_fit_ppm - x.ddepth_fit_ppm.median()
    print(
        f"order {order}: {len(x)} bins; "
        f"extraction-only depth difference median {x.ddepth_extraction_ppm.median():+.0f} ppm "
        f"(typical error {x.ddepth_extraction_err_ppm.median():.0f}); "
        f"fitted difference median {x.ddepth_fit_ppm.median():+.0f} ppm"
    )
    print(
        f"  correlation of the two per bin: {cc:.2f}; "
        f"rms after medians: extraction {xm.std():.0f} ppm, fit {fm.std():.0f} ppm, "
        f"fit minus extraction {(fm - xm).std():.0f} ppm"
    )
    for a, b2 in ((0.6, 0.75), (0.75, 0.86), (0.86, 1.0), (1.0, 1.7), (1.7, 2.9)):
        s = x[(x.wave_low >= a) & (x.wave_low < b2)]
        if len(s):
            print(
                f"  {a}-{b2} um: n={len(s)} extraction median "
                f"{s.ddepth_extraction_ppm.median() - x.ddepth_extraction_ppm.median():+.0f} ppm, "
                f"fit median {s.ddepth_fit_ppm.median() - x.ddepth_fit_ppm.median():+.0f} ppm (relative to all bins)"
            )


if __name__ == "__main__":
    main()
