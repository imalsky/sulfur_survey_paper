import numpy as np, pandas as pd
from numpy.polynomial import polynomial as P
df = pd.read_csv('nodes.csv'); k = df[(df.grid == 'kurucz') & (df.mh == -0.2)]
T = np.array([4000, 4250, 4500, 4750.]); star_T, star_g = 4143., 4.663
for col in ('bias_mean', 'u1', 'u2', 'I01'):
    out = {}
    for g in (4.5, 5.0):
        y = np.array([k[(k.teff == t) & (k.logg == g)][col].iloc[0] for t in T])
        lin = np.interp(star_T, T[:2], y[:2])                       # the cell the trilinear scheme uses (4000-4250)
        c3 = np.polyval(np.polyfit(T, y, 3), star_T)                # cubic through 4 nodes
        c2 = np.polyval(np.polyfit(T[:3], y[:3], 2), star_T)        # quadratic through 4000, 4250, 4500
        out[g] = (lin, c2, c3, y)
    wg = (star_g - 4.5) / 0.5
    comb = [(1 - wg) * out[4.5][i] + wg * out[5.0][i] for i in range(3)]
    print(f'{col}: at Teff 4143, logg 4.663, MH -0.2:  linear cell {comb[0]:.4f}  quadratic(4000-4500) {comb[1]:.4f}  cubic(4000-4750) {comb[2]:.4f}   [nodes logg4.5 {np.round(out[4.5][3],4)}, logg5.0 {np.round(out[5.0][3],4)}]')
