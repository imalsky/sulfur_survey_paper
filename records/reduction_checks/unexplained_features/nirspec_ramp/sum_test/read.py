"""Early minus late depth of the summed trace at several half-widths, against a loss of the whole box; the mix; the pipeline's weights.

python read.py ramps | depths     (Eureka! python, from the survey folder). ``ramps`` uses only the light outside transit.
Terms: gap = early minus late half's depth, % of the depth. B's gap and depth error: implied.py's response of the box's own ramp.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

ROW, HERE = Path(__file__).resolve().parents[1] / "row_test", Path(__file__).resolve().parent
sys.path.insert(0, str(ROW))
import implied  # noqa: E402

nbr, response = implied.nbr, implied.response
VISITS = ("WASP-107b_G395H", "HAT-P-1b")
HALF_WIDTHS = (0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 8.5)
SMOOTH = ((1, 4), (3, 3), (3, 5), (0, 4))
MEAN = 20


def load(name):
    s = [np.load(HERE / f"{name}_{k}.npz") for k in (1, 2, 3)]
    _, a, keep, sh = nbr.setup(f"{name}_nrs1")
    out, t = np.concatenate([i["out"] for i in s], 1).astype(float), np.concatenate([i["t"] for i in s])
    if len(t) != len(sh):
        raise ValueError(f"{name}: {len(t)} integrations, {len(sh)} in the light curve")
    return out, a, keep, sh, t


def gap(e, l, a, keep, sh, t, extra=None):
    """Early minus late depth in % of the depth, its error (scatter raised by its growth in means of 20)."""
    d0 = nbr.dep(a, keep, e + l)[0]
    x = [a[:, :3], np.gradient(sh, t) / 100, -sh / (1 - d0 * 1e-6 * sh)]
    if extra is not None:
        x.insert(2, extra)
    x, y, k = np.column_stack(x), np.log(e / l), keep.copy()
    for _ in range(4):
        c = np.linalg.lstsq(x[k], y[k], rcond=None)[0]
        z = y - x @ c
        k = keep & (abs(z) < 4 * 1.4826 * np.median(abs(z[k])))
    r = z[k]
    n = len(r) // MEAN
    grow = max(1, r[: n * MEAN].reshape(n, MEAN).mean(1).std() * MEAN**0.5 / r.std())
    return c[-1] / d0 * 1e8, np.sqrt(np.linalg.inv(x[k].T @ x[k])[-1, -1]) * r.std() * grow / d0 * 1e8, d0


def missing(f):
    """Gap and depth error, %, if the early deficit is counts that do not follow the star."""
    h = (len(f) + 1) // 2
    m = f[h:].mean() - f
    return (f[h:].mean() / f[:h].mean() - 1) * 100, m[:h].sum() / f.sum() * 100


def strength(y, e, m):
    w = m / e**2
    s, ds = (w @ y) / (w @ m), (w @ m) ** -0.5
    c = (((y - s * m) / e) ** 2).sum()
    return s, ds, c, chi2.sf(c, len(y) - 1)


def main():
    depths = sys.argv[1] == "depths"
    rows = {}
    for name in VISITS:
        out, a, keep, sh, t = load(name)
        oot = sh < 1e-6
        light = out[0][oot][:, :, 4].mean(0).sum(0)
        thirds = np.array_split(np.flatnonzero(light > 0)[np.argsort(light[light > 0])], 3)
        g = out.shape[2]
        h = (g + 1) // 2
        print(f"== {name}: {g} pairs, {len(t)} integrations")
        for b, back in enumerate(("far background", "near background")):
            for w, hw in enumerate(HALF_WIDTHS):
                if b and hw > 6:
                    continue
                y = out[b, :, :, w]
                for label, s in [("all", np.concatenate(thirds))] + [(f"third {k + 1}", x) for k, x in enumerate(thirds)]:
                    f = y[oot][:, :, s].sum(2).mean(0)
                    p = [response(f, *q) for q in SMOOTH]
                    ga, sa = missing(f)
                    text = f"   {back:15s} {hw} rows {label:8s} share {f.sum() / out[b][oot][:, :, 4][:, :, s].sum(2).mean(0).sum():.3f}; first pairs over last six {' '.join(f'{(v / f[-6:].mean() - 1) * 100:+.2f}' for v in f[:4])}; early half {(f[:h].mean() / f[h:].mean() - 1) * 100:+.2f} %; B gap " + " ".join(f"{i[0] - i[1]:+.2f}" for i in p) + " depth error " + " ".join(f"{i[2]:+.2f}" for i in p) + f"; A gap {ga:+.2f} error {sa:+.2f}"
                    if depths:
                        m, e, d0 = gap(y[:, :h][:, :, s].sum((1, 2)), y[:, h:][:, :, s].sum((1, 2)), a, keep, sh, t)
                        text += f"; MEASURED {m:+.2f} +- {e:.2f}; depth {d0:.0f} ppm"
                        rows[name, b, hw, label] = (m, e, *(i[0] - i[1] for i in p), ga)
                    if label == "all" or b == 0 and hw in (4.5, 8.5):
                        print(text)
    if not depths:
        return
    w39 = {"all": (0.59, 0.19), "third 1": (-0.35, 0.40), "third 2": (0.95, 0.30), "third 3": (0.90, 0.28)}
    b39 = {"all": (0.41, 0.49, 0.49, -0.17), "third 1": (0.04, 0.34, 0.33, -1.85), "third 2": (0.55, 0.55, 0.53, 0.44), "third 3": (0.54, 0.53, 0.56, 0.43)}
    print("== strength of B's gap")
    for hw in HALF_WIDTHS[1:]:
        for q, sm in enumerate(SMOOTH[:3]):
            for how, labels in (("whole traces", ("all",)), ("thirds", ("third 1", "third 2", "third 3"))):
                v = [rows[n, 0, hw, k] for n in VISITS for k in labels]
                ye, m = np.array([i[:2] for i in v]), np.array([i[2 + q] for i in v])
                line = f"   {hw} rows, smoothing {sm}, {how}: two planets " + "{:.2f} +- {:.2f}, chi-square {:.1f}, p {:.3f}".format(*strength(ye[:, 0], ye[:, 1], m))
                if hw == 4.5:
                    ye, m = np.vstack([ye, [w39[k] for k in labels]]), np.append(m, [b39[k][q] for k in labels])
                    line += "; with WASP-39b {:.2f} +- {:.2f}, chi-square {:.1f}, p {:.3f}".format(*strength(ye[:, 0], ye[:, 1], m))
                print(line)


if __name__ == "__main__":
    main()
