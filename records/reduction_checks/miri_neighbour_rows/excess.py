"""Scatter of contiguous n-row bins against neighbours over its white-noise expectation, 5-10 um, from single-row depths."""
import numpy as np, pandas as pd
d = pd.read_csv("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/ls.csv"); d = d[d.kind == "row"]
rng = np.random.default_rng(1)
for p, g in d.groupby("planet"):
    g = g.set_index("k").sort_index().loc[230:391]; g = g[g.index != 352]
    y, e, f = g.depth.interpolate().to_numpy(), g.err.interpolate().to_numpy(), g.flux.interpolate().to_numpy(); o = []
    def stat(v, n):
        z = []
        for i in range(0, len(v) - 3 * n + 1):
            s = [np.average(v[i + j*n:i + (j+1)*n], weights=f[i + j*n:i + (j+1)*n]) for j in range(3)]
            q = [np.sum((f[i+j*n:i+(j+1)*n] * e[i+j*n:i+(j+1)*n])**2)**.5 / f[i+j*n:i+(j+1)*n].sum() for j in range(3)]
            z.append((s[1] - (s[0] + s[2]) / 2) / np.sqrt(q[1]**2 + (q[0]**2 + q[2]**2) / 4))
        return np.sqrt(np.mean(np.square(z)))
    sm = pd.Series(y).rolling(15, center=True, min_periods=5).mean().to_numpy(); h = y - sm
    for n in (1, 2, 3, 4, 6, 8):
        null = [stat(rng.normal(0, e), n) for _ in range(200)]
        shuf = [stat((h / e)[rng.permutation(len(h))] * e, n) for _ in range(200)]
        o.append(f"n={n}: {stat(h, n):.2f} (white {np.mean(null):.2f}+-{np.std(null):.2f}, independent rows {np.mean(shuf):.2f}+-{np.std(shuf):.2f})")
    print(p, "\n   " + "\n   ".join(o))
