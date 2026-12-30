"""Our science spectra against the published ones, before offsets: level, slope, same-sign runs, SO2 and CO2 bands.

    python bands.py            writes bands.csv and prints one line per detector

Everything is on the science grid (the bins the retrieval fits); a published spectrum is averaged onto it by overlap.
A band's amplitude is its mean depth minus its continuum's, both averaged by wavelength, so a constant offset cancels.
The difference ours - published is given in ppm and in units of our own error on that amplitude (the photons are
shared, so the two are not independent). Runs: the longest stretch of one sign about the best line, with the chance
that independent residuals give one as long.
"""
import csv
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
S = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
BANDS = {  # um: band, continuum pieces
    "SO2 4.05": ((3.98, 4.12), ((3.88, 3.97), (4.12, 4.17))),
    "CO2 4.35": ((4.25, 4.45), ((3.88, 3.97), (4.12, 4.17))),
    "H2S 3.8": ((3.7, 3.96), ((3.55, 3.68), (4.12, 4.17))),
    "SO2 7.5": ((7.2, 7.9), ((6.75, 7.05), (8.0, 8.2))),
}
rng = np.random.default_rng(0)


def table(path):
    """Bin edges, depth and its error from a survey-format spectrum."""
    t = pd.read_csv(path)
    r, e = t["rp/rs"].to_numpy(), 0.5 * (t["rp/rs_err_low"] + t["rp/rs_err_hih"]).abs().to_numpy()
    o = np.argsort(t["wave_low"].to_numpy())
    return t["wave_low"].to_numpy()[o], t["wave_hig"].to_numpy()[o], (r**2)[o], (2 * r * e)[o]


def mean_in(t, pieces):
    """Wavelength-weighted mean depth over the pieces and its error; the pieces must be covered to 70 %."""
    lo, hi, d, e = t
    w = sum(np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None) for a, b in pieces)
    if w.sum() < 0.7 * sum(b - a for a, b in pieces):
        return np.nan, np.nan
    w = w / w.sum()
    return w @ d, np.sqrt((w * w) @ (e * e))


def longest_run(x):
    """Longest stretch of one sign."""
    s, best, n = np.sign(x), 1, 1
    for a, b in zip(s[1:], s[:-1]):
        n = n + 1 if a == b else 1
        best = max(best, n)
    return best


rows = []
for f in sorted(glob.glob(str(S / "data/inhouse_reductions/*/compare.json"))):
    if "_inj" in f or "WASP-127b" in f:  # WASP-127b is not in the sample
        continue
    c = json.loads(Path(f).read_text())
    for det, g in c["groups"].items():
        name = {"nrs1": "NRS1", "nrs2": "NRS2", "order1": "ORDER1", "order2": "ORDER2", "mirimage": "MIRIMAGE", "nrcalong": "NRCALONG"}[det]
        if name == "ORDER2":
            continue
        ours = table(next(Path(f).parent.glob(f"spectrum/*{name}*.csv")))
        pub = table(S / g["published_file"].replace("data/", "records/", 1))
        wl = 0.5 * (ours[0] + ours[1])
        keep, on = [], []
        for a, b in zip(*ours[:2]):
            w = np.clip(np.minimum(pub[1], b) - np.maximum(pub[0], a), 0, None)
            keep.append(w.sum() > 0.6 * (b - a) and a >= 1.02)
            on.append(w @ pub[2] / w.sum() if w.sum() > 0 else np.nan)
        keep = np.array(keep)
        dif, e, x = (ours[2] - np.array(on))[keep] * 1e6, ours[3][keep] * 1e6, wl[keep]
        p, cov = np.polyfit(x - x.mean(), dif, 1, w=1 / e, cov="unscaled")
        res = dif - np.polyval(p, x - x.mean())
        run = longest_run(res)
        chance = np.mean([longest_run(rng.normal(size=len(res))) >= run for _ in range(4000)])
        row = {"visit": c["target"], "det": name, "bins": len(dif), "level_ppm": np.average(dif, weights=1 / e**2), "our_bin_err_ppm": np.median(e),
               "slope_ppm_um": p[0], "slope_in_our_err": p[0] / np.sqrt(cov[0, 0]), "rms_about_line_ppm": res.std(), "longest_run": run, "chance": chance}
        rows.append(row)
        for lab, (band, cont) in BANDS.items():
            v = [mean_in(t, [band]) + mean_in(t, cont) for t in (ours, pub)]
            if np.all(np.isfinite(v)):
                (a, ea, b, eb), (pa, _, pb, _) = v
                row[lab] = (1e6 * (a - b), 1e6 * (pa - pb), 1e6 * np.hypot(ea, eb))
names = ["visit", "det", "bins", "level_ppm", "our_bin_err_ppm", "slope_ppm_um", "slope_in_our_err", "rms_about_line_ppm", "longest_run", "chance"]
with (HERE / "bands.csv").open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(names + [f"{b} {k}" for b in BANDS for k in ("ours_ppm", "published_ppm", "our_error_ppm")])
    for r in rows:
        w.writerow([r[k] if isinstance(r[k], (str, int)) else round(float(r[k]), 3) for k in names] + [round(float(v), 1) for b in BANDS for v in r.get(b, (np.nan,) * 3)])
for r in rows:
    print(f"{r['visit']:20s} {r['det']:9s} n {r['bins']:3d} level {r['level_ppm']:+6.0f}  bin err {r['our_bin_err_ppm']:4.0f}  slope {r['slope_ppm_um']:+6.0f} ({r['slope_in_our_err']:+.1f} err)  "
          f"rms {r['rms_about_line_ppm']:4.0f}  run {r['longest_run']:2d} (chance {r['chance']:.2f})  "
          + "  ".join(f"{b}: {v[0]:.0f} vs {v[1]:.0f} ({(v[0] - v[1]) / v[2]:+.1f} err)" for b in BANDS if (v := r.get(b))))
