"""ln Z of a finished simple fit under another folder's data, by reweighting its posterior.

    python other_data.py CASE FITTED_FOLDER OTHER_FOLDER NPROC N [GAS]
"""
import sys
from multiprocessing import get_context
from pathlib import Path

import numpy as np

case, a, b, nproc, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
gas = sys.argv[6:7]
sys.argv = ["fit.py", case, a, str(nproc), *gas]
import fit

o = np.load(Path(b) / "observations.npz")
u = np.isfinite(o["sigma"])
assert np.array_equal(o["wl_lo"][u], fit.lo) and np.array_equal(o["group"][u].astype(str), fit.g)
here, other = (fit.y, fit.s), (o["depth"][u], o["sigma"][u])
z = dict(np.load(fit.HERE / f"{fit.tag}_fit.npz", allow_pickle=True))
w = np.exp(z["log_w"] - z["log_w"].max())
i = np.random.default_rng(0).choice(len(w), n, p=w / w.sum())


def both(j):
    p = dict(zip(z["names"], z["x"][j]))
    out = []
    for fit.y, fit.s in (here, other):
        out.append(fit.log_l(p))
    return out


if __name__ == "__main__":
    print("depth differs by at most %.1f ppm; errors by a median factor %.3f" % (1e6 * np.abs(here[0] - other[0]).max(), np.median(other[1] / here[1])))
    with get_context("fork").Pool(nproc) as pool:
        L = np.array(pool.map(both, i, chunksize=8))
    assert np.allclose(L[:, 0], z["log_l"][i], atol=1e-6)
    d = L[:, 1] - L[:, 0]
    r = np.exp(d - d.max())
    print(fit.tag, "ln Z fitted %.2f, on the other data %.2f +- %.2f, effective samples %.0f of %d, best chi2 of these %.1f" % (z["log_z"], z["log_z"] + np.log(r.mean()) + d.max(), r.std() / r.mean() / n**0.5, r.sum() ** 2 / (r**2).sum(), n, -2 * (L[:, 1].max() + 0.5 * np.log(2 * np.pi * other[1] ** 2).sum())))
