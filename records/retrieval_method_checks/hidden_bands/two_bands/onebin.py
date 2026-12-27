"""Hidden-band scores with one hidden bin left out of the score at a time, from the true spectra of the last round.  python onebin.py CLOUD"""

import sys
import numpy as np
from scipy.special import logsumexp
import emulate as E

C = sys.argv[1]
f, m = np.load(E.HERE / f"spectra_{C}_5.npz"), np.load(E.HERE / f"points_{C}_5.npz")
for name in "AB":
    h = E.hidden(name)
    k = np.logical_not(h)
    cut = [None, *np.flatnonzero(h)]
    s = []
    for cs2 in (True, False):
        q = m["case"] == E.CASES.index((name, cs2))
        d = np.nan_to_num(f["d"][q])
        lt = E.ln_p(d, k)
        lw = lt - E.ln_p(m["emulated"][q], k)
        s.append(
            [
                logsumexp(lw + E.ln_p(d, k | (h & (np.arange(h.size) != (-1 if c is None else c)))) - lt)
                - logsumexp(lw)
                for c in cut
            ]
        )
    for c, a, b in zip(cut, *s):
        print(C, "hide", name, "all" if c is None else f"without {E.GROUP[c]} {E.S['wl'][c]:.3f}", round(a - b, 2))
