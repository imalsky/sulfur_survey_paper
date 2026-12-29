"""What correcting every mode would do to the final fits, by reweighting, beside NIRSpec alone. NIRISS and MIRI stay as they are.

python planets.py OUT     (the retrieval's python on CPU, from the vulcan-retrieval root). NIRCam's size is b x B: 0.55 (range 0.25 to 1).
"""
import sys
import types
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SUM = HERE.parent / "sum_test"
TESTS = HERE.parents[3] / "retrieval_method_checks/final_fit_repeats/tests.py"
T = types.ModuleType("tests")
T.__file__ = str(TESTS)
exec(compile(TESTS.read_text().split("\nOUT.mkdir(")[0], T.__file__, "exec"), T.__dict__)


def curve(tag):
    v = np.load(HERE / f"curve_{tag}.npz")
    return lambda wl: -np.interp(wl, v["wl"], v["err"][:, 0])


def h395(case, det):
    names = [case] if (SUM / f"bins_{case}_{det}.npz").exists() else [c for c in ("wasp107b", "hatp1b", "wasp39b") if (SUM / f"bins_{c}_{det}.npz").exists()]
    v = [np.load(SUM / f"bins_{c}_{det}.npz") for c in names]
    return lambda wl: np.mean([np.interp(wl, i["wl"], i["change"][0, 0]) for i in v], 0)


def mean(*tags):
    return lambda wl: np.mean([curve(t)(wl) for t in tags], 0)


F3 = ["WASP-107b_F322W2_nrcalong", "HD209458b_F322W2_nrcalong"]
F4 = ["WASP-107b_F444W_nrcalong", "WASP-80b_F444W_nrcalong", "HD209458b_F444W_nrcalong"]
NAME = {"wasp107b": "WASP-107b", "wasp80b": "WASP-80b", "hd209458b": "HD209458b"}


def change(case, group, b):
    if group in ("NRS1", "NRS2"):
        return h395(case, group.lower())
    if group == "G395M":
        return curve({"hatp12b": "HAT-P-12b_nrs1", "wasp166b": "WASP-166b_nrs1"}[case])
    if group in ("F322W2", "F444W"):
        own = [t for t in (F3 if group == "F322W2" else F4) if t.startswith(NAME.get(case, "none"))]
        f = mean(*(own or (F3 if group == "F322W2" else F4)))
        return lambda wl: b * f(wl)
    return None


CASES = "wasp39b wasp107b hatp1b wasp15b wasp96b hatp30b ngts2b hatp26b toi1130b hatp12b wasp166b wasp80b hd209458b hd189733b gj3470b".split()
for case in CASES:
    f = T.fit(case)
    groups = list(dict.fromkeys(f.group))
    cam = [g for g in groups if g in ("F322W2", "F444W")]
    for label, use, b in (("NIRSpec", "N", 0), ("all, NIRCam x0.55", "NC", 0.55), ("all, NIRCam x0.25", "NC", 0.25), ("all, NIRCam x1", "NC", 1.0), ("NIRCam alone x0.55", "C", 0.55)):
        if ("C" in use and not cam and use != "NC") or (use == "NC" and not cam) or (use == "N" and len(cam) == len([g for g in groups if g not in ("NIRISS", "MIRI")])):
            continue
        d, text = f.obs["depth"].copy(), []
        for g in groups:
            if g in ("NIRISS", "MIRI") or (g in cam and "C" not in use) or (g not in cam and "N" not in use):
                continue
            k = f.group == g
            c = change(case, g, b)(f.obs["wl"][k]) / 100 * f.obs["depth"][k]
            d[k] += c
            text.append(f"{g} {1e6 * c.min():+.0f} to {1e6 * c.max():+.0f} ppm")
        print(f"   {case}: {'; '.join(text)}")
        f.record("modes", label, 1.0, f.weigh(f.log_l(depth=d)))
