"""Recovered depth change per column, its white-light ratio and its structure fraction, per step or per method.

usage:
  analyse.py chain F_DIR ORIG_DIR INJ_DIR            every step file present in both folders (run_chain.py)
  analyse.py synth F_DIR NPZ [NPZ ...]               synth_1f.py results

Per column: dhat = -sum_t r s / sum_t s^2 over the in-transit integrations, r = A_inj / A_orig - 1 of the box sums,
s = (1 - f) / delta the injected transit shape per unit depth. The columns are averaged in blocks of BLOCK, then
dhat - delta = a + b (delta - delta_white) is fitted, delta_white the flux-weighted mean of delta over the order.
Printed: the flux-weighted white ratio sum(w dhat) / sum(w delta), and the structure fraction 1 + b, with errors from
the block scatter.
"""

import sys
from pathlib import Path

import numpy as np

BLOCK = 20
IN_TRANSIT = 0.5
BAND_UM = {
    "order1": (0.85, 2.81),
    "order2": (0.63, 0.85),
}  # the production science bands (extensive_methods.md, SOSS Bins)


def banded(z, k):
    """The f_<order>.npz arrays restricted to the order's science band."""
    m = (z["wave"] >= BAND_UM[k][0]) & (z["wave"] <= BAND_UM[k][1])
    return {"columns": z["columns"][m], "delta_depth": z["delta_depth"][m], "f": z["f"][:, m], "wave": z["wave"][m]}


def recovered(a_o, a_i, cols, delta, f, keep_all=False):
    use = np.abs(f - 1).max(axis=1) > IN_TRANSIT * np.abs(f - 1).max()
    ao, ai = a_o[:, cols], a_i[:, cols]
    w = np.median(ao[np.logical_not(use)], axis=0) if np.any(np.logical_not(use)) else np.median(ao, axis=0)
    good = (w > 0) & np.all(ao[use] > 0, axis=0)
    r = ai[use] / np.where(ao[use] > 0, ao[use], 1) - 1
    s = (1 - f[use]) / delta
    dhat = -np.sum(r * s, axis=0) / np.sum(s * s, axis=0)
    if keep_all:
        return np.where(good, dhat, np.nan), delta, w
    return dhat[good], delta[good], w[good]


CLIP = 0.15  # columns whose dhat / delta lies further than this from the median are left out (NaN or flagged pixels)


def clean(dhat, delta):
    q = dhat / delta
    return np.isfinite(q) & (np.abs(q - np.nanmedian(q)) < CLIP)


def summary(dhat, delta, w):
    ok = clean(dhat, delta)
    dhat, delta, w = dhat[ok], delta[ok], w[ok]
    white = np.sum(w * delta) / np.sum(w)
    ratio = np.sum(w * dhat) / np.sum(w * delta)
    n = dhat.size // BLOCK
    order = np.arange(n * BLOCK)
    bd = dhat[order].reshape(n, BLOCK).mean(axis=1)
    bx = delta[order].reshape(n, BLOCK).mean(axis=1)
    x, y = bx - white, bd - bx
    design = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    res = y - design @ coef
    err = np.sqrt(np.diag(np.sum(res**2) / (n - 2) * np.linalg.inv(design.T @ design)))
    return ratio, 1 + coef[1], err[1], white, n, int(ok.size - ok.sum())


def fmt(name, order, dhat, delta, w):
    ratio, frac, ferr, white, n, dropped = summary(dhat, delta, w)
    return (
        f"{name:34s} {order}: white ratio {ratio:.4f}, structure fraction {frac:.4f} +- {ferr:.4f} "
        f"({dhat.size} columns, {dropped} clipped, {n} blocks, white change {white * 1e6:.1f} ppm)"
    )


def main() -> None:
    mode, fdir = sys.argv[1], Path(sys.argv[2])
    fz = {k: banded(np.load(fdir / f"f_{k}.npz"), k) for k in ("order1", "order2")}
    if mode == "chain":
        o, i = Path(sys.argv[3]), Path(sys.argv[4])
        tags = sorted(set(p.name for p in o.glob("*.npz")) & set(p.name for p in i.glob("*.npz")))
        prev = {}
        for tag in tags:
            zo, zi = np.load(o / tag), np.load(i / tag)
            for k in ("order1", "order2"):
                z = fz[k]
                cur = recovered(zo[k], zi[k], z["columns"], z["delta_depth"], z["f"], keep_all=True)
                good = np.isfinite(cur[0])
                print(fmt(tag.removesuffix(".npz"), k, cur[0][good], cur[1][good], cur[2][good]))
                if k in prev:
                    # the step's own transfer: this step's dhat against the previous step's, as the expected change
                    both = good & clean(prev[k][0], prev[k][1]) & clean(cur[0], cur[1])
                    print("   " + fmt("transfer of this step", k, cur[0][both], prev[k][0][both], cur[2][both]))
                prev[k] = cur
    else:
        for path in sys.argv[3:]:
            z = np.load(path)
            amp = float(z["amp"])
            for level in ("group", "both"):
                for k in ("order1", "order2"):
                    f = 1 + amp * (fz[k]["f"] - 1)
                    print(
                        fmt(
                            f"{Path(path).stem} {level}",
                            k,
                            *recovered(
                                z[f"orig_{level}_{k}"],
                                z[f"syn_{level}_{k}"],
                                fz[k]["columns"],
                                amp * fz[k]["delta_depth"],
                                f,
                            ),
                        )
                    )


if __name__ == "__main__":
    main()
