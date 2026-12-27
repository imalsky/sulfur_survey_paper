"""White light curves of two arms against each other and the paper, integration by integration: the size of real setting differences next to the floor from random changes. wlc.py ARM..."""
import glob, sys
import h5py, numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt9779_src")
from digit import white

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace/"


def smooth(x, n=9):
    return np.array([np.median(x[max(0, k - n):k + n + 1]) for k in range(len(x))])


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
ok = (i < len(t)) & (i >= 0)
i, f = i[ok], f[ok]
hp = lambda x: (x / np.median(x) - smooth(x / np.median(x))) * 1e6
rf, rn = hp(f), hp(base[i])
for arm in sys.argv[1:]:
    ra = hp(curve(arm)[1][i])
    g = (abs(ra) < 800) & (abs(rf) < 800) & (abs(rn) < 800)
    print(f"{arm:12s} minus paper rms {(ra-rf)[g].std():5.1f}  corr {np.corrcoef(ra[g], rf[g])[0,1]:.3f} | minus N rms {(ra-rn)[g].std():5.1f} | scatter {ra[g].std():.0f}, paper {rf[g].std():.0f}")
