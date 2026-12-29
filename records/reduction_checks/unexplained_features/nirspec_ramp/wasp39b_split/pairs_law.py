"""nir_by_reading.py on WASP-39b's saved reading pairs, with a flux step at the tilt event. Run from the survey folder."""
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
src = Path("records/reduction_checks/miri_count_rate/even_shift/nir_by_reading.py").read_text()
R = [np.load(here / f"pairs/{n}.npz") for n in (1, 2, 3)]
np.savez(
    here / "pairs/WASP-39b_nrs1.npz",
    t=np.concatenate([r["t"] for r in R]),
    lin=np.concatenate([r["lin"] for r in R]),
    level=np.median([r["level"] for r in R], 0),
    good=np.all([r["good"] for r in R], 0),
)
a, saved = "return q, np.c_[np.ones(N), u, u**2, -sh], keep, sh", "/scratch/imalsky/unknowns/nir/{tag}.npz"
if src.count(a) != 1 or src.count(saved) != 1:
    raise SystemExit("nir_by_reading.py has changed")
step = "keep[[0, 270, 271, 272]] = False\n    return q, np.c_[np.ones(N), u, u**2, -sh, ix >= 270], keep, sh"
sys.argv = ["", "WASP-39b_nrs1"]
exec(src.replace(saved, str(here) + "/pairs/{tag}.npz").replace(a, step), {"__name__": "__main__"})
