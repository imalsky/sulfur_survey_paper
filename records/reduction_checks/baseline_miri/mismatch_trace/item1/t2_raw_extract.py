"""T2: aperture light curves straight from the raw (uncal) ramps of one visit: no dark, linearity, reset, jump, flat or gain.
Per integration and pixel a least-squares slope over a window of groups (DN/group); aperture sum over the trace columns minus the mean of the
background columns; per detector row.  Several group windows -> tests group trimming and charge-level dependence.
usage: t2_raw_extract.py TARGET OUTNPZ"""
import sys, glob, numpy as np, astropy.io.fits as fits
tgt, out = sys.argv[1], sys.argv[2]
P='/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions'
fs = sorted(glob.glob(f'{P}/{tgt}/uncal/*mirimage_uncal.fits'))
R0, R1 = 130, 400            # detector rows kept (5-12.5 um is 392..140)
AP = np.arange(31, 42)       # trace columns 36 +- 5 (Stage 3: src 36, spec_hw 5)
BG = np.r_[11:25, 48:61]     # Stage 3 background columns (bg_hw 11, ywindow 11-60)
with fits.open(fs[0], memmap=False) as h:
    ng = h['SCI'].header['NAXIS3']
print(tgt, len(fs), "files; groups", ng, flush=True)
# windows in group indices [a, b) (0-based); the pipeline drops the last group and fits all others.
if ng >= 90:
    WIN = {"all1_99": (1, 99), "early1_35": (1, 35), "early1_20": (1, 20), "mid20_80": (20, 80), "late60_99": (60, 99), "late35_99": (35, 99), "drop5_99": (5, 99), "drop10_99": (10, 99), "all0_100": (0, 100), "all1_100": (1, 100)}
elif ng >= 30:
    WIN = {"all1_ng-1": (1, ng - 1), "early1_20": (1, 20), "late20_end": (20, ng - 1), "drop5": (5, ng - 1), "all0_ng": (0, ng)}
else:
    WIN = {"all1_ng-1": (1, ng - 1), "all0_ng": (0, ng), "g1_end": (1, ng)}
names = list(WIN)
Wm = np.zeros((len(names), ng), np.float32)
for i, n in enumerate(names):
    a, b = WIN[n]; k = np.arange(a, b, dtype=np.float64); kk = k - k.mean()
    Wm[i, a:b] = (kk / (kk**2).sum()).astype(np.float32)
nrow = R1 - R0
star_all, bg_all, rowfull = [], [], None
for fn in fs:
    with fits.open(fn, memmap=False) as h:
        d = h['SCI'].data[:, :, R0:R1, :]          # (nint, ng, rows, 72), float32 after BZERO
    nint = d.shape[0]
    sl = np.empty((nint, len(names), nrow, 72), np.float32)
    flat = d.reshape(nint, ng, -1)
    for i in range(nint):
        sl[i] = (Wm @ flat[i]).reshape(len(names), nrow, 72)
    del d, flat
    ap = sl[..., AP].sum(-1)                     # (nint, win, rows)
    bg = sl[..., BG].mean(-1)
    star_all.append(ap - len(AP) * bg); bg_all.append(bg)
    print(fn.split('/')[-1], nint, flush=True)
star = np.concatenate(star_all); bg = np.concatenate(bg_all)
np.savez(out, star=star, bg=bg, names=np.array(names), rows=np.arange(R0, R1), wins=np.array([WIN[n] for n in names]))
print("saved", out, star.shape)
