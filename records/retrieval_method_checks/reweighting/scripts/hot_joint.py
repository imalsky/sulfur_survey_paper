"""The rule of correct.py on rows solved with hot UV cross sections: hot_joint.py SHIFT_DIR NAME ...

SHIFT_DIR/<NAME>.npz holds the paired spectra of the rows solved again (room and hot, on the run's bins). Each row's weight is the
ratio of its likelihood under the final spectra, exact mixing and hot cross sections to the one it was drawn with.
"""
import sys
from argparse import Namespace
from pathlib import Path

import numpy as np
import spotcube
import spots as S
from correct import smooth
from hfit import conditional

MIRI = {"wasp80b", "hd209458b", "hatp12b", "wasp39b"}
for name in sys.argv[2:]:
    final = S.HERE / "newdata_final" if name.split("_")[0] in MIRI else None
    run, old = spotcube.load(name, Namespace(data=final, add=[], soss=False))
    if run.names[0] == "p0":
        z = np.load(S.HERE / "runs" / name / "spectra.npz")
        run.th, run.names = z["theta"], [str(k) for k in z["names"]]
    z = np.load(Path(sys.argv[1]) / f"{name}.npz")
    p = z["eight_pick"]
    flat = np.ptp(run.iw[p] / run.iw.max())
    run.th, run.h, iw = run.th[p], run.h[p], np.full(len(p), 1 / len(p))
    res = {}
    for lab in ("room", "hot"):
        run.mu, run.iw = z[f"eight_{lab}_depth"], iw
        ll = conditional(run)[0]
        ok = np.isfinite(ll - old[p])
        lw, k = smooth((ll - old[p])[ok])
        w = np.zeros(len(p))
        w[ok] = np.exp(lw)
        sh = []
        for q, par in S.PAR.items():
            v = run.th[:, run.names.index(par)]
            sh.append((w @ v - v.mean()) / v.std())
        res[lab] = (1 / (w**2).sum() / len(p), k, sh, np.exp(lw).max())
    a, b = res["room"], res["hot"]
    worst = max(abs(x) for x in b[2][:4])
    print(f"{name:32s} {len(p):4d} rows  share kept: other corrections {a[0]:.2f}, with hot {b[0]:.2f}  k {b[1]:.2f}  top weight {b[3]:.2f}  total shift " + " ".join(f"{q} {x:+.2f}" for q, x in zip(S.PAR, b[2])) + f"  {'ok' if b[0] >= 0.2 and b[1] <= 0.7 and worst <= 1 else 'FAILS'}  (iw spread {flat:.2f})", flush=True)
