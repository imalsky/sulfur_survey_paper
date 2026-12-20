"""Off-trace statistics (orig, in transit, pixels with a rate) and the refpix step's row structure."""

import sys
import numpy as np

src = open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/analyze.py").read()
sys.argv = [sys.argv[0], "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/nircam_s1/work", "inj"]
exec(src.split('print("pixels without')[0])
TG = 0.681
ld = lambda v, t: np.asarray(np.load(W / v / "dump" / f"{t}_sci.npy", mmap_mode="r")[use]).astype(np.float64)
J = ld("orig", "08_jump")
a = {"slope of per-group median": [], "median of CDS rates": [], "mean of CDS rates": [], "skew (mean-median)/MAD": []}
prof = np.zeros(64)
profn = np.zeros(64)
cols = range(0, col.size, 4)
for j in cols:
    c = col[j]
    x = np.where(GOOD[:, None, :, c], J[:, :, :, c], np.nan)[:, :, ref[j]]  # [nu, ng, nref]
    r = (x[:, -1] - x[:, 0]) / (3 * TG)
    med = np.nanmedian(x, axis=2)
    a["slope of per-group median"].append(np.mean((med[:, -1] - med[:, 0]) / (3 * TG)))
    a["median of CDS rates"].append(np.mean(np.nanmedian(r, axis=1)))
    a["mean of CDS rates"].append(np.mean(np.nanmean(r, axis=1)))
    mad = np.nanmedian(np.abs(r - np.nanmedian(r, axis=1)[:, None]), axis=1)
    a["skew (mean-median)/MAD"].append(np.mean((np.nanmean(r, axis=1) - np.nanmedian(r, axis=1)) / mad))
    rr = np.where(GOOD[:, :, c], (J[:, -1, :, c] - J[:, 0, :, c]) / (3 * TG), np.nan)
    yy = np.arange(64) - trace[j] + 32
    ok = (yy >= 0) & (yy < 64)
    prof[yy[ok]] += np.nanmedian(rr, axis=0)[ok]
    profn[yy[ok]] += 1
for k, v in a.items():
    print(f"{k}: {np.mean(v):.3f}")
p = prof / np.maximum(profn, 1)
print("median CDS rate by row offset from the trace, DN/s (offsets -27..-15 and 15..27):")
print(
    "  ",
    " ".join(f"{p[32 + d]:.1f}" for d in range(-27, -14)),
    "|",
    " ".join(f"{p[32 + d]:.1f}" for d in range(15, 28)),
)
# refpix: what the step subtracts, on trace rows against the off-trace rows, as a CDS rate
S, R = ld("orig", "04_superbias"), ld("orig", "05_refpix")
corr = S - R  # [nu, ng, ny, nx] subtracted by refpix
num = den = 0.0
for j in cols:
    c = col[j]
    k = inj[j]
    cc = (corr[:, -1, :, c] - corr[:, 0, :, c]) / (3 * TG)
    lv = np.median(cc[:, ref[j]], axis=1)[:, None]
    num += np.sum((fu[:, j] - 1)[:, None] * (cc[:, k] - lv))
    rr = (J[:, -1, :, c] - J[:, 0, :, c]) / (3 * TG)
    den += np.sum((fu[:, j] - 1)[:, None] * (rr[:, k] - np.median(rr[:, ref[j]], axis=1)[:, None]))
print(f"refpix correction on the injected rows minus off-trace, as a share of the intended change: {num / den:.6f}")
dS = ld("inj", "04_superbias") - S
dR = ld("inj", "05_refpix") - R
print(f"inj minus orig: largest difference between the superbias and refpix outputs {np.max(np.abs(dS - dR)):.3g} DN")
