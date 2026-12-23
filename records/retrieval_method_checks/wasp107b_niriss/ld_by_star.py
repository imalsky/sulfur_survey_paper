"""How much the SOSS light curves of each star prefer free limb darkening, and which way, per band."""

import sys
from pathlib import Path
import numpy as np
from multiprocessing import Pool

S = Path(__file__).resolve().parent
sys.argv = ["x", "WASP-107b", "none"]
SRC = S.parents[1] / "reduction_checks/shared_orbit_position_terms/run_planet.py"
code = SRC.read_text()
exec(compile(code[: code.index("\nD = [load(")], str(SRC), "exec"))
D = {
    v: load(v + "_SOSS", "order1") for v in ("WASP-107b", "TOI-1130b", "HAT-P-12b", "WASP-39b", "WASP-96b", "WASP-166b")
}


def job(a):
    """Return one bin's depth, error, chi-square, number of points and limb darkening."""
    v, k, m = a
    d = D[v]
    r = rlib.fit_channel(
        d["time"],
        d["flux"][k],
        d["err"][k],
        d["mask"][k],
        d["orbit"],
        d["ld"][k],
        steps=d["steps"],
        clip=d["clip"],
        ld_mode=m,
    )
    return r[0] * 1e6, r[1] * 1e6, r[3], r[4], *r[2]


if __name__ == "__main__":
    with Pool(4) as p:
        for v, d in D.items():
            w = d["wave"]
            ks = [k for k in range(len(w)) if 1.02 < w[k] < 2.46]
            A, B = (np.array(p.map(job, [(v, k, m) for k in ks], chunksize=4), float) for m in ("fixed", "free"))
            w = w[ks]
            rise = (A[:, 2] / B[:, 2] - 1) * B[:, 3]
            dd = B[:, 0] - A[:, 0]
            L = lambda u: u[:, 0] * 0.5 + u[:, 1] * 0.25
            q = lambda x, a, b: np.nanmedian(x[(w >= a) & (w < b)])
            print(
                f"{v:10s} bins {len(ks)} chi2 rise of fixed LD {np.nansum(rise):.0f} (expect {2 * len(ks)})"
                " | depth free-fixed, share of depth in 1e-3: "
                + ", ".join(
                    f"{a}-{b} {q((dd - np.nanmedian(dd)) / A[:, 0] * 1e3, a, b):+.1f}"
                    for a, b in ((1.02, 1.35), (1.35, 1.6), (1.6, 1.75), (1.75, 2.05), (2.05, 2.46))
                )
                + " | u1 free-model "
                + ", ".join(
                    f"{q((B[:, 4] - np.array(d['ld'])[ks, 0]), a, b):+.3f}"
                    for a, b in ((1.02, 1.35), (1.35, 1.6), (1.6, 1.75), (1.75, 2.05), (2.05, 2.46))
                ),
                flush=True,
            )
