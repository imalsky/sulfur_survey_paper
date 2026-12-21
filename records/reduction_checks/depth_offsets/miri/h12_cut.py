"""HAT-P-12b: no ramp with a 1.3 h and 1.4 h start cut (Dyrek et al. 2024's CASCADe/TEATRO recipe on WASP-107b MIRI; not stated for this visit)."""
import numpy as np, pandas as pd
from lsqlib import OUT, load, offset_change, run
L = load("HAT-P-12b_MIRI_LRS"); base = pd.read_csv(OUT / "base_HAT-P-12b_MIRI_LRS.csv")
t = L["d"].time.values; dt = np.median(np.diff(t)) * 86400
print(f"integration {dt:.2f} s, visit {(t[-1]-t[0])*24:.2f} h")
ctrl = run(L, ramp="fixed").depth
for h in (1.3, 1.4):
    cut = int(round(h * 3600 / dt)); r = run(L, ramp="none", cut=cut)
    print(h, cut, {k: round(v, 1) for k, v in offset_change(base, r.depth, ctrl).items()})
