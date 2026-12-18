"""Counts per pixel near 10 um in the three in-house MIRI LRS visits, and the reference files of Stage 1 across row 242.

Part A: per detector row, the brightest pixel of the time-median frame (Stage 3 medflux, electrons per integration),
converted to DN per integration (medflux / gain; medflux is background-subtracted, so star + background is checked
against WASP-39b calints, DN/s x EFFINTTM), per group, and the background per pixel. Part B: per row at the trace
columns, the Stage 1 reference files
(linearity 0032, dark 0102, reset 0080, gain 0042) and whether any changes at row 242. 'second' column: linearity,
the depth multiplier d ln S_corr / d ln S_raw; dark/reset/gain, trace columns minus background columns 11-24, 48-60.
Writes logs/counts.csv,
logs/refscan.csv; prints a summary.

usage: counts.py   (CRDS_PATH set to the CRDS cache that holds the MIRI files above)
"""

import glob
import os
from pathlib import Path

import h5py
import numpy as np
import astropy.io.fits as fits

PAPER = Path(__file__).resolve().parents[5]
OUT = str(Path(__file__).resolve().parents[1] / "logs")
REF = f"{os.environ['CRDS_PATH']}/references/jwst/miri"
TFRAME = 0.15904
VIS = {"W39": ("WASP-39b_MIRI_LRS", 100), "H12": ("HAT-P-12b_MIRI_LRS", 150), "W80": ("WASP-80b_MIRI_LRS", 29)}
gain_full = fits.getdata(f"{REF}/jwst_miri_gain_0042.fits", "SCI")
ROW0 = 528  # SLITLESSPRISM SUBSTRT2 529 (1-based): subarray row r is full-frame row r + 528
gain_sub = gain_full[ROW0 : ROW0 + 416, 0:72]

rows_out = []
for key, (tgt, ng) in VIS.items():
    fn = glob.glob(f"{PAPER}/data/inhouse_reductions/{tgt}/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn, "r") as f:
        med = f["medflux"][:].astype(float)  # (ncol, nrow): y = detector column, x = detector row
        x = f["x"][:].astype(int)  # detector rows
        y = f["y"][:].astype(int)  # detector columns
        w = f["wave_1d"][:].astype(float)
        sky = f["skylev"][:].astype(float)  # (nint, nrow) background per pixel, electrons per integration
    skym = np.nanmedian(sky, 0)
    for i, r in enumerate(x):
        prof = med[:, i]
        j = int(np.nanargmax(prof))
        g = gain_sub[r, y[j]]
        dn_int = prof[j] / g
        rows_out.append(
            (
                key,
                r,
                w[i],
                y[j],
                prof[j],
                dn_int,
                dn_int / ng,
                skym[i] / g,
                np.nansum(prof[max(j - 1, 0) : j + 2]) / g,
                dn_int + skym[i] / g,
                (dn_int + skym[i] / g) / ng,
            )
        )

# check the conversion on WASP-39b calints (DN/s): DN per integration = rate x EFFINTTM
S2 = glob.glob(f"{PAPER}/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage2/S2_*")[0]
with fits.open(sorted(glob.glob(f"{S2}/*calints.fits"))[3]) as f:
    rate = np.nanmedian(f["SCI"].data[:, :, :], 0)
    eff = f[0].header["EFFINTTM"]
chk = []
for key, r, wl, c, e, dn, dng, sk, core, tot, totg in rows_out:
    if key == "W39" and r in (230, 242, 250, 270):
        chk.append((r, c, tot, rate[r, c] * eff))
print(
    "W39 check: row, col, (medflux + skylev)/gain, calints DN/s x EFFINTTM:",
    [(a, b, round(d1), round(d2)) for a, b, d1, d2 in chk],
)

with open(f"{OUT}/counts.csv", "w") as fo:
    fo.write(
        "visit,row,wave_um,peak_col,peak_e_per_int,peak_dn_per_int,peak_dn_per_group,bkg_dn_per_int_per_pix,core3_dn_per_int,total_dn_per_int,total_dn_per_group\n"
    )
    for r in rows_out:
        fo.write(",".join(str(v) if isinstance(v, (str, int, np.integer)) else f"{v:.5g}" for v in r) + "\n")

print("\nA. brightest pixel per integration (DN) and per group, background per pixel (DN per integration)")
for key in VIS:
    rr = [r for r in rows_out if r[0] == key]
    for lo, hi in [(8.0, 9.0), (9.0, 9.5), (9.5, 10.0), (10.0, 10.5), (10.5, 11.0), (11.0, 12.0)]:
        s = [r for r in rr if lo <= r[2] < hi]
        print(
            f"  {key} {lo:4.1f}-{hi:4.1f} um rows {min(r[1] for r in s)}-{max(r[1] for r in s)}: peak DN/int "
            f"{np.median([r[5] for r in s]):7.0f}  DN/group {np.median([r[6] for r in s]):6.1f}  "
            f"bkg DN/int/pix {np.median([r[7] for r in s]):6.0f}  star+bkg DN/int {np.median([r[9] for r in s]):6.0f} "
            f"per group {np.median([r[10] for r in s]):6.1f}"
        )
    s = {r[1]: r for r in rr}
    print(f"  {key} rows 236-248 star+bkg DN/int: " + " ".join(f"{s[k][1]}:{s[k][9]:.0f}" for k in range(236, 249)))

# Part B: reference files at the trace columns across row 242
lin = fits.getdata(f"{REF}/jwst_miri_linearity_0032.fits", "COEFFS")[:, ROW0 : ROW0 + 416, 0:72].astype(float)
dark = fits.open(f"{REF}/jwst_miri_dark_0102.fits")["SCI"].data  # (nint 3, ngroup 350, 416, 72)
reset = fits.open(f"{REF}/jwst_miri_reset_0080.fits")["SCI"].data  # (2, 10, 416, 72)
COLS = np.arange(33, 40)
BGC = np.r_[11:25, 48:61]


def linslope(c, d0, R):
    """Mean slope of the corrected ramp over R raw DN from raw level d0, relative to the raw slope."""
    P = lambda d: sum(c[k] * d**k for k in range(5))
    return (P(d0 + R) - P(d0)) / R


rec = []
for r in range(200, 291):
    for d0 in (10000.0, 20000.0):
        for R in (2000.0, 6000.0, 12000.0):
            v = np.array([linslope(lin[:, r, cc], d0, R) for cc in COLS])
            vlow = np.array([linslope(lin[:, r, cc], d0, R * 0.98) for cc in COLS])
            g = 1 + (np.log(v) - np.log(vlow)) / np.log(1 / 0.98)  # depth multiplier d ln S_corr / d ln S_raw
            rec.append(("lin", r, d0, R, float(np.mean(v)), float(np.mean(g))))
    for it in range(3):
        dk = dark[it, 1:99, r, :]
        dslope = (dk[-1] - dk[0]) / (98 * TFRAME)  # DN/s over groups 2-99, as for a 100-group ramp
        rec.append(
            (
                f"dark_int{it}",
                r,
                0,
                0,
                float(np.mean(dslope[COLS])),
                float(np.mean(dslope[COLS]) - np.mean(dslope[BGC])),
            )
        )
    for it in range(2):
        rs = reset[it, :, r, :]
        rec.append(
            (f"reset_int{it}", r, 0, 0, float(np.mean(rs[:, COLS])), float(np.mean(rs[:, COLS]) - np.mean(rs[:, BGC])))
        )
    rec.append(
        (
            "gain",
            r,
            0,
            0,
            float(np.mean(gain_sub[r, COLS])),
            float(np.mean(gain_sub[r, COLS]) - np.mean(gain_sub[r, BGC])),
        )
    )

with open(f"{OUT}/refscan.csv", "w") as fo:
    fo.write("ref,row,d0_dn,ramp_dn,value_trace_cols,second\n")
    for x in rec:
        fo.write(",".join(str(v) if isinstance(v, str) else f"{v:.6g}" for v in x) + "\n")

print(
    "\nB. reference files, trace columns 33-39: rows 230-241 (10.0-10.2 um, 'r>10') "
    "against rows 242-253 (9.8-10.0 um, 'r<10')"
)
import collections

grp = collections.defaultdict(list)
for x in rec:
    grp[(x[0], x[2], x[3])].append(x)
for k, v in grp.items():
    b = [x for x in v if 242 <= x[1] <= 253]
    rd = [x for x in v if 230 <= x[1] <= 241]
    w = [x for x in v if 200 <= x[1] <= 290]
    sd = np.std([x[4] for x in w])
    print(
        f"  {k[0]:10s} d0 {k[1]:6.0f} R {k[2]:6.0f}: value r<10 {np.mean([x[4] for x in b]):.6g} "
        f"r>10 {np.mean([x[4] for x in rd]):.6g} "
        f"(row-to-row sd {sd:.3g});  second r<10 {np.mean([x[5] for x in b]):.6g} "
        f"r>10 {np.mean([x[5] for x in rd]):.6g}"
    )
