"""Recovery of the injected spectra (inject.py): per 0.25 um bin, depth(injected) - depth(null), against the injected
delta x (1 - depth(null)) (the injection multiplies the real transit). Same fit as s3_splits.py.
Writes logs/inj_recovery.csv.

usage: inj_analysis.py WORK_DIR   (the folder inject.py wrote into)
"""

import glob
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from s3_splits import PAPER, Fit, load, wmean  # noqa: E402

W = sys.argv[1]
OUT = str(Path(__file__).resolve().parents[1] / "logs")


def h5(mode):
    """The Stage 3 spectra file of one injection mode."""
    return glob.glob(f"{W}/inj_{mode}/Stage3/*/ap5_bg11/*SpecData.h5")[0]


def inj(mode, lam):
    """The injected depth change (ppm) of a mode at wavelength `lam` (um)."""
    if mode == "smooth":
        return 2000.0 + 300.0 * (lam - 9.5)
    return np.where(lam < 10.0, 2000.0, 1000.0)


opn, w, t, x = load("W39", h5("null"))
fz = Fit(t, "W39", np.ones(len(t), bool))
edges = np.arange(5.0, 12.01, 0.25)
dn = {}
for lo in edges[:-1]:
    s = (w >= lo) & (w < lo + 0.25)
    dn[lo] = fz.fit(opn[:, s].sum(1))
rows = []
for mode in ("smooth", "step"):
    op, w2, t2, x2 = load("W39", h5(mode))
    assert np.array_equal(w, w2) and np.array_equal(t, t2)
    print(
        f"== {mode}: bin, null depth, injected-mode depth, "
        f"recovered delta, expected delta x (1 - d), recovered - expected"
    )
    rec, exp, err = [], [], []
    for lo in edges[:-1]:
        s = (w >= lo) & (w < lo + 0.25)
        d, e = fz.fit(op[:, s].sum(1))
        expd = float(np.mean(inj(mode, w[s]))) * (1 - dn[lo][0] / 1e6)
        rec.append(d - dn[lo][0])
        exp.append(expd)
        err.append(dn[lo][1])
        rows.append((mode, lo, lo + 0.25, dn[lo][0], dn[lo][1], d, d - dn[lo][0], expd))
        print(
            f"  {lo:5.2f}-{lo + 0.25:5.2f} {dn[lo][0]:8.0f} {d:8.0f} {d - dn[lo][0]:8.1f} "
            f"{expd:8.1f} {d - dn[lo][0] - expd:+7.1f}"
        )
    rec, exp, err = map(np.array, (rec, exp, err))
    lo_e = edges[:-1]

    def contrast(v):
        """10-11 minus 9-10 um, with the step's weights."""
        b = wmean(v[(lo_e >= 9.0) & (lo_e < 10.0)], err[(lo_e >= 9.0) & (lo_e < 10.0)])[0]
        r = wmean(v[(lo_e >= 10.0) & (lo_e < 11.0)], err[(lo_e >= 10.0) & (lo_e < 11.0)])[0]
        return r - b

    res = rec - exp
    print(
        f"  recovered minus expected: rms {np.sqrt(np.mean(res**2)):.1f} ppm, "
        f"max |.| {np.abs(res).max():.1f} ppm over 28 bins "
        f"(the bins' own depth errors are {err.min():.0f}-{err.max():.0f} ppm)"
    )
    print(
        f"  10-11 minus 9-10 (same weights as the step): recovered {contrast(rec):+.1f} ppm, "
        f"injected {contrast(exp):+.1f} ppm,"
        f" difference {contrast(rec) - contrast(exp):+.1f} ppm"
    )
with open(f"{OUT}/inj_recovery.csv", "w") as fo:
    fo.write("mode,wlo,whi,null_depth_ppm,null_err_ppm,inj_depth_ppm,recovered_ppm,expected_ppm\n")
    for r in rows:
        fo.write(",".join(str(v) if isinstance(v, str) else f"{v:.2f}" for v in r) + "\n")
