"""What the box loss (B) would do to the nine final fits with NRS1, by reweighting.

python planets.py OUT      (the retrieval's python on CPU, from the vulcan-retrieval root). Measured curves: WASP-107b, HAT-P-1b, WASP-39b (bins_*.npz).
The other six take the mean of the three, by wavelength, and the smallest and largest of them as a range.
"""

import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[3] / "retrieval_method_checks/final_fit_repeats/tests.py"
MEASURED = ("wasp107b", "hatp1b", "wasp39b")
ASSUMED = ("wasp15b", "wasp96b", "hatp30b", "ngts2b", "hatp26b", "toi1130b")
src = TESTS.read_text().split("\nOUT.mkdir(")[0]
T = types.ModuleType("tests")
T.__file__ = str(TESTS)
exec(compile(src, T.__file__, "exec"), T.__dict__)
curves = {d: {c: np.load(HERE / f"bins_{c}_{d.lower()}.npz") for c in MEASURED if (HERE / f"bins_{c}_{d.lower()}.npz").exists()} for d in ("NRS1", "NRS2")}
rows = {}
for case in MEASURED + ASSUMED:
    f = T.fit(case)
    for dets in (("NRS1",), ("NRS1", "NRS2")):
        if case == "wasp107b" and len(dets) == 2:
            continue  # its fit has no NRS2
        for label in ("own", "own, smoothing 1", "own, smoothing 2") if case in MEASURED else ("mean curve", *MEASURED):
            d = f.obs["depth"].copy()
            text = []
            for det in dets:
                use = f.group == det
                wl, depth, w = f.obs["wl"][use], f.obs["depth"][use], f.obs["sigma"][use] ** -2
                k = int(label[-1]) if label[-1].isdigit() else 0
                each = {c: np.interp(wl, v["wl"], v["change"][k, 0]) for c, v in curves[det].items()}
                c = each.get(case if case in MEASURED else label, np.mean(list(each.values()), 0)) / 100 * depth
                mean = np.average(c, weights=w)
                if len(dets) == 1:
                    c = c - mean
                d[use] += c
                text.append(f"{det} {1e6 * c.min():+.0f} to {1e6 * c.max():+.0f} (mean {1e6 * mean:+.0f})")
            name = f"{'+'.join(dets)}, {label}"
            print(f"   {case}: change {'; '.join(text)} ppm")
            _, ok = f.record("box", name, 1.0, f.weigh(f.log_l(depth=d)))
            rows[case, len(dets), label] = (T.table[-1]["SC"], ok)
