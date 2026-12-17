"""Single-number checks the report cites, run on the pilot's own outputs.

usage: spot_checks.py PILOT_DIR
PILOT_DIR is the pilot work folder (it holds runs/, the arms' outputs, and record/, the record's Zenodo files).
1. Pixel (838, calints row 34): its ratio to the mean of columns 836, 837, 839 and 840, by quarter of the visit.
2. Column 838 in the record and "both" arms: medflux at the trace and the flux ratio to columns 836-840,
   out of and in transit.
3. Stellar flux past column 1724 (where the Stage 1 row-by-row level is taken): rows 35, 10 and 100 of rateints.
4. NaN fractions of the glbs_rxr Stage 1 and 2 products.
5. The 3.174 um bin: per-column depth differences (ours - record) of the columns in it.
6. The 3.375 um bin: points the record's Stage 4 masked.
"""

import pathlib
import sys

import h5py
import numpy as np
from astropy.io import fits
from column_depths import depths

RUNS = pathlib.Path("runs")  # in PILOT_DIR
ZEN = pathlib.Path("record") / "ZENODO"  # in PILOT_DIR
RECORD_S3 = ZEN / "1_TIME_SERIES_SPECTRA" / "NIRCam_F322W2_Spectra.h5"
RECORD_LC = ZEN / "3_SPECTROSCOPIC_LIGHT_CURVES" / "NIRCam_F322W2" / "R100" / "S4_wasp39b_ap0_bg0_LCData.h5"
T1, T4 = 59782.9417, 59783.0613  # contacts, BMJD_TDB (Carter et al. 2024 Table 1 orbit)
COL, ROW = 838, 34


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def one(pilot: pathlib.Path, pattern: str) -> pathlib.Path:
    """Return the single file matching a glob under the pilot's runs/."""
    files = sorted((pilot / RUNS).glob(pattern))
    if len(files) != 1:
        raise SystemExit(f"{pattern}: {len(files)} files")
    return files[0]


def main() -> None:
    """Print the six checks."""
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    pilot = pathlib.Path(sys.argv[1])
    cal = sorted((pilot / RUNS).glob("record/Stage2/S2_*/*calints.fits"))
    pix = np.concatenate([fits.getdata(f, "SCI")[:, ROW, COL - 2 : COL + 3] for f in cal])
    r = pix[:, 2] / np.nanmean(pix[:, [0, 1, 3, 4]], axis=1)
    quarters = [round(float(np.nanmedian(q)), 4) for q in np.array_split(r, 4)]
    say(f"1. pixel ({COL}, row {ROW}) / neighbours: median {np.nanmedian(r):.4f}, by quarter {quarters}")

    for arm in ("record", "both"):
        with h5py.File(one(pilot, f"{arm}/Stage3/S3_*/ap9_bg14/*SpecData.h5")) as h:
            x, t = h["x"][()], h["time"][()]
            i = int(np.where(x == COL)[0][0])
            spec = h["optspec"][()][:, i - 2 : i + 3].astype(float)
            med = h["medflux"][()][:, i]
        ratio = spec[:, 2] / spec[:, [0, 1, 3, 4]].mean(axis=1)
        out = (t < T1 - 0.01) | (t > T4 + 0.01)
        inn = np.abs(t - 0.5 * (T1 + T4)) < 0.3 * (T4 - T1)
        say(
            f"2. {arm}: medflux column {COL} rows 26-30 {np.round(med[26:31]).astype(int).tolist()}; "
            f"flux / neighbours out {np.median(ratio[out]):.5f}, in {np.median(ratio[inn]):.5f}"
        )

    rate = fits.getdata(one(pilot, "record/Stage1/S1_*/*seg002*rateints.fits"), "SCI")
    m = np.nanmedian(rate[:20], axis=0)
    for c in (1650, 1700, 1724, 1750, 1800, 1900, 2040):
        say(
            f"3. columns {c}-{c + 9}: row 35 {np.nanmedian(m[35, c : c + 10]):.2f}, row 10 "
            f"{np.nanmedian(m[10, c : c + 10]):.2f}, row 100 {np.nanmedian(m[100, c : c + 10]):.2f} DN/s"
        )

    for stage, pattern in (("Stage1", "rateints"), ("Stage2", "calints")):
        sci = fits.getdata(one(pilot, f"glbs_rxr/{stage}/S*/*seg002*{pattern}.fits"), "SCI")
        say(f"4. glbs_rxr {stage} seg002 {pattern}: shape {sci.shape}, NaN fraction {np.isnan(sci).mean():.4f}")

    with h5py.File(pilot / RECORD_LC) as lc:
        lo, hi, mask = lc["wave_low"][()], lc["wave_hi"][()], lc["mask"][()]
    with (
        h5py.File(one(pilot, "record/Stage3/S3_*/ap9_bg14/*SpecData.h5")) as a,
        h5py.File(pilot / RECORD_S3) as b,
    ):
        t, x, w = b["time"][()], b["x"][()], b["wave_1d"][()]
        ours, rec = a["optspec"][()].astype(float), b["optspec"][()].astype(float)
    k = int(np.argmin(np.abs(0.5 * (lo + hi) - 3.174)))
    sel = (w >= lo[k]) & (w < hi[k])
    d = (depths(t, ours[:, sel]) - depths(t, rec[:, sel])) * 1e6
    big = np.argsort(-np.abs(d))[:5]
    say(
        f"5. bin {lo[k]:.4f}-{hi[k]:.4f} um, columns {x[sel][0]}-{x[sel][-1]}: per-column ours - record median "
        f"{np.median(d):+.0f} ppm, std {np.std(d):.0f}; largest {[(int(x[sel][j]), round(float(d[j]))) for j in big]}"
    )
    k = int(np.argmin(np.abs(0.5 * (lo + hi) - 3.375)))
    say(f"6. bin {lo[k]:.4f}-{hi[k]:.4f} um: the record's Stage 4 masks {int(mask[k].sum())} of {mask.shape[1]} points")


if __name__ == "__main__":
    main()
