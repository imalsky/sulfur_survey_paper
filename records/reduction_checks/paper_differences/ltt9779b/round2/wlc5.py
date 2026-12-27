"""White light curves of the one-segment arms against the replica N and the paper (integrations 1470-1665). wlc5.py [ARM...]"""
import glob, os, sys
import h5py, numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"


def curve(arm):
    p = sorted(glob.glob(W + arm + "/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5", recursive=True))[-1]
    with h5py.File(p, "r") as h:
        t, F, m = h["time"][()], h["data"][()].astype(float), h["mask"][()].astype(bool)
    s = np.nanmedian(F, 1)
    N = np.where(np.logical_or(m, np.isnan(F)), np.nan, F) / s[:, None]
    N = np.where(np.isnan(N), np.nanmean(N, 0)[None], N)
    return t, (N * s[:, None]).sum(0) / s.sum()


t, base = curve("N")
tt, f = white()
i = np.round((tt - t[0]) / np.median(np.diff(t))).astype(int)
ok = (i >= 1470) & (i <= 1665)
i, f = i[ok], f[ok]


def flat(y):
    y = (y / np.median(y) - 1) * 1e6
    x = np.arange(len(y))
    return y - np.polyval(np.polyfit(x, y, 2), x)


rf, rn = flat(f), flat(base[i])
arms = sys.argv[1:] or [os.path.basename(p) for p in glob.glob(W + "fast/*") if glob.glob(p + "/data/inhouse_reductions/LTT9779b/nrs2/Stage4_pub/**/*LCData.h5", recursive=True)]
rows = [((rn - rf).std(), 0.0, np.corrcoef(rn, rf)[0, 1], rn.std(), "N, full run")]
for a in arms:
    ra = flat(curve("fast/" + a)[1][i - 1470])
    rows.append(((ra - rf).std(), (ra - rn).std(), np.corrcoef(ra, rf)[0, 1], ra.std(), a))
print(f"points {len(i)}, paper scatter {rf.std():.0f} ppm")
for r in sorted(rows):
    print(f"{r[4]:14s} minus paper {r[0]:6.1f}  minus N {r[1]:6.1f}  corr {r[2]:.3f}  scatter {r[3]:.0f}")
