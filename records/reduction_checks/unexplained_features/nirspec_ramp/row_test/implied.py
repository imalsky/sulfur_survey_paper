"""The depth that cause B implies: every count is a function of (light x time since reset), so a transit and a shorter ramp do the same.

python implied.py      (Eureka! python, from the survey folder). d ln(count) / d ln(light) = d ln(count) / d ln(time), read from the ramp outside
transit. It gives the early minus late gap of the summed columns, and what the depth of the whole ramp misses, by brightness and by bin of the fit.
"""

import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("nbr", "records/reduction_checks/miri_count_rate/even_shift/nir_by_reading.py")
nbr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nbr)
SETS = {
    "WASP-107b_G395H_nrs1": (Path("/scratch/imalsky/unknowns/nir/WASP-107b_G395H_nrs1.npz"), "wasp107b"),
    "HAT-P-1b_nrs1": (Path("/scratch/imalsky/unknowns/nir/HAT-P-1b_nrs1.npz"), "hatp1b"),
    "WASP-39b_nrs1": (Path("scratch/w39_early_readings/pairs/WASP-39b_nrs1.npz"), "wasp39b"),
}


def response(f, skip, deg):
    """d ln(count) / d ln(light) - 1, in %: early half, late half, whole ramp."""
    g = len(f)
    mid = np.arange(g) + 1.5  # groups since the reset
    c = np.polynomial.Chebyshev.fit(mid[skip:], f[skip:], deg)
    t = np.arange(g + 1) + 1.0
    whole = c.integ()
    r = lambda a, b: ((c(t[b]) * t[b] - c(t[a]) * t[a]) / (whole(t[b]) - whole(t[a])) - 1) * 100  # noqa: E731
    h = (g + 1) // 2
    return np.array([r(0, h), r(h, g), r(0, g)])


def main():
    for tag, (path, _) in SETS.items():
        if tag.startswith("WASP-39b"):
            real = np.load
            np.load = lambda p, *a, _f=real, _q=path, **k: _f(_q if str(p).endswith(f"{tag}.npz") else p, *a, **k)  # noqa: B023
        q, a, keep, sh = nbr.setup(tag)
        if tag.startswith("WASP-39b"):
            np.load = real
            keep[[0, 270, 271, 272]] = False
            a = np.c_[a, np.arange(len(a)) >= 270]
        y, good = q["lin"].astype(float), np.flatnonzero(q["good"])
        g = y.shape[1]
        out = sh < 1e-6
        col = y[out][:, :, good].mean(0)
        flux = col.sum(0)
        h = (g + 1) // 2
        print(f"== {tag}: {g} pairs, {len(good)} columns")
        for name, s in [("all", np.arange(len(good)))] + [(f"third {k + 1}", x) for k, x in enumerate(np.array_split(np.argsort(flux), 3))]:
            e, l = y[:, :h][:, :, good[s]].sum((1, 2)), y[:, h:][:, :, good[s]].sum((1, 2))
            r = e / l
            d0 = nbr.dep(a, keep, e + l)[0]
            x = np.c_[a[:, :3], np.gradient(sh, q["t"] if len(q["t"]) == len(sh) else np.arange(len(sh))) / 100, a[:, 4:], -sh / (1 - d0 * 1e-6 * sh)]
            k = keep.copy()
            for _ in range(4):
                c = np.linalg.lstsq(x[k], np.log(r[k]), rcond=None)[0]
                z = np.log(r) - x @ c
                k = keep & (abs(z) < 4 * 1.4826 * np.median(abs(z[k])))
            err = np.sqrt(np.linalg.inv(x[k].T @ x[k])[-1, -1] * z[k].var())
            f = col[:, s].sum(1)
            text = []
            for skip, deg in ((0, 4), (1, 4), (3, 3), (3, 5)):
                p = response(f, min(skip * (4 if g > 40 else 1), g // 3), deg)
                text.append(f"{p[0] - p[1]:+.2f}/{-p[2]:+.2f}")
            print(f"   {name:8s} light {flux[s].mean() / 1e4:.2f}e4: measured gap {c[-1] / d0 * 1e8:+.2f} +- {err / d0 * 1e8:.2f} %; B gap / true minus measured depth, %, four smoothings: " + "  ".join(text))
        # by column block: does the correction follow the light?
        blocks = np.array_split(np.arange(len(good)), 30)
        for skip, deg in ((1, 4), (3, 3)):
            m = np.array([-response(col[:, b].sum(1), min(skip * (4 if g > 40 else 1), g // 3), deg)[2] for b in blocks])
            fl = np.array([flux[b].mean() for b in blocks]) / 1e5
            w = np.polyfit(fl, m, 1)
            print(f"   30 blocks along the detector, skip {skip} degree {deg}: correction {m.mean():+.2f} % (spread {m.std():.2f}); slope with light {w[0]:+.2f} % per 1e5 e-, where the line at full size has +1.20 (K = {w[0] / 1.2:+.2f})")
            print("      " + " ".join(f"{v:+.2f}" for v in m))


if __name__ == "__main__":
    main()
