"""Where, in (integration, column), does the record's flux fall below our clipped exoTEDRF 2.3.0 rerun?

r[i, x] = record / ours per detector column, each column normalised by its median over the out-of-transit
integrations outside windows A and B. The reset artifact's rows at integration i (1-indexed jj = i + 1 < mx) are
[mx - (jj + 2), mx - jj) (utils.mask_reset_artifact). Each cell is labelled by where that band sits against the box
(trace ypos +- 4): offset = band centre - ypos. Printed: the flux-weighted mean of r - 1 (ppm) in integrations
1-65 by offset (cells with the band outside the box are 'out'), in all columns, with a moving-block bootstrap of
integrations (blocks of 5).
usage: artmap.py DET [OURS_NPZ]   (default: round2 nom_<det>_detclip.npz)
"""
import sys

import numpy as np
from astropy.io import fits

P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper"
DET = sys.argv[1]
ours = np.load(sys.argv[2] if len(sys.argv) > 2 else f"{P}/scratch/wasp96b_gap/round2/out/nom_{DET}_detclip.npz")["flux"]
h = fits.open(f"{P}/scratch/wasp96b_gap/zen/WASP-96b_Zenodo/Light_Curves/WASP-96_{DET}_box_spectra_fullres.fits")
rec = h[3].data.astype(float)
ypos = np.load(f"{P}/scratch/wasp96b_gap/out/raw/{DET}_E.npz")["ypos"]
n, nx = rec.shape
mx = 62 if DET == "nrs1" else 58
ok = np.isfinite(rec).all(0) & np.isfinite(ours).all(0) & (np.nanmedian(ours, 0) > 0) & (np.nanmedian(rec, 0) > 0)
cols = np.where(ok)[0]
A = np.arange(38, 54) if DET == "nrs1" else np.arange(26, 54)
B = np.arange(140, 152)
base = np.r_[np.arange(1, 66), np.arange(141, 152)]
base = np.setdiff1d(base, np.r_[A, B])
r = rec[:, cols] / ours[:, cols]
r /= np.median(r[base], 0)
w = np.median(ours[:, cols], 0)
off = np.full((n, len(cols)), np.nan)
for i in range(min(n, mx - 1)):
    jj = i + 1
    r0, r1 = mx - (jj + 2), mx - jj
    c = 0.5 * (r0 + r1)
    yp = ypos[cols]
    inbox = (r1 > yp - 4) & (r0 < yp + 4)
    off[i] = np.where(inbox, np.round(c - yp), np.nan)
I = np.arange(1, 66)
rng = np.random.default_rng(3)
draws = [np.concatenate([np.arange(s, s + 5) for s in rng.choice(I[:-4], size=13)]) for _ in range(300)]


def stat(sel_fn, idx):
    num = den = 0.0
    for i in idx:
        m = sel_fn(i)
        num += np.sum((r[i, m] - 1) * w[m])
        den += np.sum(w[m])
    return num / den * 1e6 if den > 0 else np.nan


print(f"{DET}: {len(cols)} columns; record/ours - 1 (ppm), integrations 1-65, by artifact band offset from trace")
cases = [("out", lambda i: np.isnan(off[i]))] + [(f"{o:+d}", (lambda o: lambda i: off[i] == o)(o)) for o in range(-5, 6)]
for name, fn in cases:
    ncell = sum(fn(i).sum() for i in I)
    if ncell == 0:
        continue
    v = stat(fn, I)
    e = np.nanstd([stat(fn, d) for d in draws])
    print(f"  offset {name:>4s}  cells {ncell:6d}  {v:+8.1f} +- {e:5.1f}")
# per-integration white ratio: all columns, and with the band's cells removed
print("  per-integration (all cols | band cells removed | band cells only), ppm:")
for i in range(20, 66, 3):
    m = ~np.isnan(off[i])
    a = np.sum((r[i] - 1) * w) / w.sum() * 1e6
    b = np.sum((r[i, ~m] - 1) * w[~m]) / w[~m].sum() * 1e6
    c = np.sum((r[i, m] - 1) * w[m]) / w[m].sum() * 1e6 if m.any() else np.nan
    print(f"    int {i:3d}  {a:+8.1f} | {b:+8.1f} | {c:+8.1f}  (band cols {m.sum()})")
