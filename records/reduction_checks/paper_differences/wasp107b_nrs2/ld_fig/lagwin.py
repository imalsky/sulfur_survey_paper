"""Lag scan in windows along each detector: digitised q vs our free q, and hp(published depth) vs digitised dq1."""
import sys
import numpy as np, pandas as pd
tag = sys.argv[1] if len(sys.argv) > 1 else ""
H = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107b_nrs2/ld_fig"
hp = lambda y, n=15: y - pd.Series(y).rolling(n, center=True, min_periods=1).median().to_numpy()
dig = pd.read_csv(f"{H}/digitised{tag}.csv")
for det in ("nrs1", "nrs2"):
    t = pd.read_csv(f"{H}/fits_{det}.csv")
    g = dig[dig.det == det].reset_index(drop=True)
    j = np.array([np.argmin(np.abs(g.wave.to_numpy() - w)) for w in t.wave])
    amb = (g.q1_amb | g.q2_amb).to_numpy()
    q1d, q2d = g.q1.to_numpy(), g.q2.to_numpy()
    yq1, yq2 = hp(t.free_q1.to_numpy()), hp(t.free_q2.to_numpy())
    ydep = hp(t.sing_d.to_numpy())
    line1 = t.q1_line.to_numpy()
    for w, sel in enumerate(np.array_split(np.arange(len(t)), 6)):
        out = []
        for lab, y, src in (("q1", yq1, hp(q1d)), ("q2", yq2, hp(q2d)), ("dep-dq1", ydep, None)):
            r = []
            for lag in (-1, 0, 1):
                k = j[sel] + lag
                ok = (k >= 0) & (k < len(g))
                kk = k[ok]
                ok2 = np.logical_not(amb[kk])
                if src is None:
                    x = (q1d[kk] - line1[sel][ok])[ok2]
                else:
                    x = src[kk][ok2]
                r.append(np.corrcoef(x, y[sel][ok][ok2])[0, 1])
            out.append(f"{lab} " + " ".join(f"{v:+.2f}" for v in r))
        print(f"{tag or 'base'} {det} win{w} {t.wave.iloc[sel[0]]:.2f}-{t.wave.iloc[sel[-1]]:.2f}: " + " | ".join(out))
