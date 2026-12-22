"""Which table bin is each NRS1/NRS2 marker? Lag scan of the digitised q (high-passed) against our own free-fit q."""
import sys
import numpy as np, pandas as pd
W8 = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2"
def hp(y, n=15):
    return y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()
ld = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/WASP-107b_checks/g395h_slope/logs/ld_coeffs.csv")
for tag in sys.argv[1:]:
    g = pd.read_csv(f"{W8}/ld_fig/digitised{tag}.csv")
    for det in ("nrs1", "nrs2"):
        s = g[g.det == det].reset_index(drop=True)
        fr = pd.read_csv(f"{W8}/ld/case_free_our_orbit_nospotmask_{det}.csv")
        wv = ld[ld.det == det].sort_values("ch").wave.to_numpy()
        out = []
        for q in ("q1", "q2"):
            ours = hp(fr[q].to_numpy())
            j = np.array([np.argmin(np.abs(s.wave.to_numpy() - x)) for x in wv])
            res = []
            for lag in range(-3, 4):
                k = j + lag
                ok = (k >= 0) & (k < len(s))
                a = hp(s[q].to_numpy())[k[ok]]
                okk = np.logical_not(s[f"{q}_amb"].to_numpy()[k[ok]])
                res.append(f"{lag:+d}:{np.corrcoef(a[okk], ours[ok][okk])[0,1]:+.2f}")
            out.append(f"{q} " + " ".join(res))
        print(tag, det, " | ".join(out))
