"""Step 2d: the two parts that carry Zhang's all-at-once change, limb darkening and orbit, alone and together, on
our bins and production light curves (no x, y, spot or bin change), to size their interaction."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib322 import LOGS, ORBIT, fit_all, line, load  # noqa: E402

base = pd.read_csv(f"{LOGS}/s1_baseline.csv")
ld = pd.read_csv(f"{LOGS}/s2_ld.csv")
wave, d0, e0 = base.wave.to_numpy(), base.d_lsq.to_numpy(), base.e_emcee.to_numpy()
dp, ep = base.d_pub.to_numpy(), base.e_pub.to_numpy()
u_stag = ld[["u1_stag", "u2_stag"]].to_numpy()
A_Z, B_Z = 0.5 * (8.882 + 8.886), 0.5 * (0.6660 + 0.6671)
ORB_Z = {"t0": ORBIT["t0"], "a": A_Z, "inc": float(np.degrees(np.arccos(B_Z / A_Z)))}
lc = load()
res = {"wave": wave}
for name, kw in (
    ("Stagger u1 fixed, u2 free", dict(u=u_stag, fitkw=dict(fit_u2=True))),
    ("orbit Zhang adopted", dict(orbit=ORB_Z)),
    ("Stagger u1 fixed, u2 free + orbit Zhang", dict(u=u_stag, orbit=ORB_Z, fitkw=dict(fit_u2=True))),
    ("MPS u1 fixed, u2 free + orbit Zhang", dict(orbit=ORB_Z, fitkw=dict(fit_u2=True))),
    ("Stagger both fixed + orbit Zhang", dict(u=u_stag, orbit=ORB_Z)),
):
    r = fit_all(lc, **kw)
    d = r.depth.to_numpy()
    res[name] = d
    extra = f"; median fitted u2 {np.median(r.u2):.3f}" if "u2" in r else ""
    print(line(name, wave, d, d0, e0, dp, ep, extra + f"; summed chi2 {np.sum(r.chi2):.1f}"), flush=True)
print("baseline summed chi2 %.1f" % np.sum(fit_all(lc).chi2))
pd.DataFrame(res).to_csv(f"{LOGS}/s10_pairs.csv", index=False)
