"""Does each mode lose or gain light along the ramp, and what does it do to the depth? One table a set.

python modes.py      (Eureka! python, from the survey folder). Terms as in sum_test/read.py: B = the counts depend on light x time only.
"""

import importlib.util as u
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
for p in ("row_test", "sum_test"):
    sys.path.insert(0, str(HERE.parent / p))
import charge  # noqa: E402
from implied import SETS, nbr, response  # noqa: E402

s = u.spec_from_file_location("sumread", HERE.parent / "sum_test/read.py")
S = u.module_from_spec(s)
s.loader.exec_module(S)
NIR = Path("/scratch/imalsky/unknowns/nir")
FILES = dict.fromkeys(
    ("WASP-107b_G395H_nrs1", "HAT-P-1b_nrs1", "HAT-P-12b_nrs1", "WASP-166b_nrs1", "WASP-107b_F322W2_nrcalong", "WASP-107b_F444W_nrcalong",
     "WASP-80b_F444W_nrcalong", "HD209458b_F322W2_nrcalong", "HD209458b_F444W_nrcalong"), NIR)
BAD = 0.03  # a column whose first or second half is off its neighbours' ratio by this is left out


def load(tag):
    path, real = FILES[tag] / f"{tag}.npz", np.load
    np.load = lambda p, *a, **k: real(path if str(p).endswith(f"{tag}.npz") else p, *a, **k)
    q, a, keep, sh = nbr.setup(tag)
    np.load = real
    y, good = q["lin"].astype(float), q["good"].copy()
    if tag.endswith("nrs1") and "G395H" in tag or tag == "HAT-P-1b_nrs1":
        good[:560] = False
    f, h = y[sh < 1e-6].mean(0), (y.shape[1] + 1) // 2
    r = f[0] / f[h:].mean(0)
    c = np.flatnonzero(good)
    near = np.array([np.median(r[c[max(0, i - 40) : i + 41]]) for i in range(len(c))])
    out = np.abs(r[c] - near) > BAD
    return q, y, c[np.logical_not(out)], a, keep, sh, out.sum()


def smooths(n):
    return ((1, 4), (3, 3), (3, 5)) if n > 12 else ((0, 3), (1, 3), (1, 2)) if n > 6 else ((0, min(2, n - 2)), (0, 1)) if n > 2 else ((0, 1),)


def main():
    for tag in FILES:
        if not (FILES[tag] / f"{tag}.npz").exists():
            print("no file yet:", tag)
            continue
        q, y, g, a, keep, sh, left = load(tag)
        n, oot = y.shape[1], sh < 1e-6
        t = q["t"] if len(q["t"]) == len(sh) else np.arange(len(sh)).astype(float)
        h, light = (n + 1) // 2, y[oot][:, :, g].mean(0).sum(0)
        print(f"== {tag}: {len(y)} integrations, {n} pairs, {len(g)} columns ({left} left out), level {np.round(np.atleast_1d(q['level'])[-1])} DN")
        for lab, c in [("all", g)] + [(f"third {k + 1}", g[i]) for k, i in enumerate(np.array_split(np.argsort(light), 3))]:
            z = y[:, :, c].sum(2)
            f = z[oot].mean(0)
            m, e, d = S.gap(z[:, :h].sum(1), z[:, h:].sum(1), a, keep, sh, t)
            r = [response(f, *k) for k in smooths(n)]
            ref = f[-min(6, max(n // 3, 1)) :].mean()
            print(f"   {lab:8s} depth {d:.0f}; first pairs over last, %: {' '.join(f'{(v / ref - 1) * 100:+.2f}' for v in f[:5])}; MEASURED gap {m:+.2f} +- {e:.2f}; B gap " + " ".join(f"{i[0] - i[1]:+.2f}" for i in r)
                  + "; B depth error " + " ".join(f"{i[2]:+.2f}" for i in r) + "; A gap {:+.2f}, error {:+.2f}".format(*S.missing(f)))
        ends = [response(y[oot][:, :, b].sum(2).mean(0), *smooths(n)[0])[2] for b in np.array_split(g, 6)]
        print("   B depth error in six parts along the detector:", " ".join(f"{v:+.2f}" for v in ends))
        if n < 6:
            continue
        b = np.array_split(g, len(g) // charge.SIZE)
        F = y[oot].mean(0)
        rate, lum = np.array([F[:, i].mean(1) for i in b]), np.array([F[:, i].mean(1).sum() for i in b])
        rng = np.random.default_rng(1)
        for skip, deg in ((0, 4), (1, 3)):
            best, x2 = charge.fit([(rate, lum)], skip, deg)
            draw = []
            for _ in range(40):
                k = (rng.integers(0, len(b), len(b) // 4 + 1)[:, None] + np.arange(4)).ravel()[: len(b)] % len(b)
                draw.append(charge.fit([(rate[k], lum[k])], skip, deg)[0])
            print(f"   exponent b, first {skip} left out, degree {deg}: {best:+.2f} +- {np.std(draw):.2f}; light x{lum.max() / lum.min():.2f}; scatter {1e2 * (x2.min() / rate[:, skip:].size) ** 0.5:.3f} %, at 0 {1e2 * (np.interp(0, charge.GRID, x2) / rate[:, skip:].size) ** 0.5:.3f}, at 1 {1e2 * (np.interp(1, charge.GRID, x2) / rate[:, skip:].size) ** 0.5:.3f}")


if __name__ == "__main__":
    main()
