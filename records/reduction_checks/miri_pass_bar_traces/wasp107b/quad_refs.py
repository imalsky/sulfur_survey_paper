"""Is the curved residual pattern special to ours? Delta chi2 of a quadratic over a line in wavelength, on the bar's
residuals (sigma units), for ours and for each pair of published reductions on the same 34 (Welbanks: 33) bins.

usage: python quad_refs.py
"""

import numpy as np
import pandas as pd

from stats import quad_sig
from w107lib import HERE, bar, production

D = pd.read_csv(HERE / "refs_dyrek_three.csv").iloc[2:36].reset_index(drop=True)
W = pd.read_csv(HERE / "refs_welbanks.csv").iloc[0:33].reset_index(drop=True)
prod = production()
wave = prod.wave.to_numpy()
s = slice(1, 34)
pairs = {
    "ours vs Eureka!": (prod.depth * 1e6, prod.err * 1e6, D.eureka_ppm, D.eureka_err_ppm, slice(None)),
    "ours vs CASCADe": (prod.depth * 1e6, prod.err * 1e6, D.cascade_ppm, D.cascade_err_ppm, slice(None)),
    "ours vs TEATRO": (prod.depth * 1e6, prod.err * 1e6, D.teatro_ppm, D.teatro_err_ppm, slice(None)),
    "CASCADe vs Eureka!": (D.cascade_ppm, D.cascade_err_ppm, D.eureka_ppm, D.eureka_err_ppm, slice(None)),
    "TEATRO vs Eureka!": (D.teatro_ppm, D.teatro_err_ppm, D.eureka_ppm, D.eureka_err_ppm, slice(None)),
    "CASCADe vs TEATRO": (D.cascade_ppm, D.cascade_err_ppm, D.teatro_ppm, D.teatro_err_ppm, slice(None)),
}
for name, (d1, e1, d2, e2, sl) in pairs.items():
    d1, e1, d2, e2 = (np.asarray(a, float)[sl] for a in (d1, e1, d2, e2))
    b = bar(d1, e1, d2, e2, wave[sl])
    dq, red = quad_sig(b["resid"], wave[sl])
    print(f"{name:20s} dchi2(quad - line) {dq:6.2f}  reduced chi2 about the quadratic {red:.2f}")
d1 = np.asarray(W.depth_ppm, float)
b = bar(d1, W.err_ppm, D.eureka_ppm[s], D.eureka_err_ppm[s], wave[s])
print(f"{'Welbanks vs Eureka!':20s} dchi2(quad - line) {quad_sig(b['resid'], wave[s])[0]:6.2f}")
b = bar(prod.depth[s] * 1e6, prod.err[s] * 1e6, d1, W.err_ppm, wave[s])
print(f"{'ours vs Welbanks':20s} dchi2(quad - line) {quad_sig(b['resid'], wave[s])[0]:6.2f}")
