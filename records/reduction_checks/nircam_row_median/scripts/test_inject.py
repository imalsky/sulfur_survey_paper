"""Unit test of s12.inject on one copied segment: split into 2 parts, inject part 1 (MODE inj), and check that
(raw - raw') / ((g + 1) TGROUP) averages to delta * star where star is large, and that the mean rounding bias is
zero. usage: test_inject.py TARGET UNCALFILE WORKDIR"""
import os
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import s12  # noqa: E402


def main():
    target, uncal, work = sys.argv[1:4]
    os.makedirs(f"{work}/parts/", exist_ok=True)
    parts = s12.split(uncal, f"{work}/parts/", 2)
    with fits.open(parts[0]) as h:
        before = h["SCI"].data.astype(np.float64)
        tg = float(h[0].header["TGROUP"])
        tf = float(h[0].header["TFRAME"])
        zb = h["ZEROFRAME"].data.astype(np.float64) if "ZEROFRAME" in h else None
    s12.R = work  # model npz goes to the work dir
    os.makedirs(f"{work}/{target}", exist_ok=True)
    cache = {}
    s12.inject(parts[0], target, "inj", cache)
    with fits.open(parts[0]) as h:
        after = h["SCI"].data.astype(np.float64)
        za = h["ZEROFRAME"].data.astype(np.float64) if "ZEROFRAME" in h else None
    star, dep = cache["star"], cache["dep"]
    import batman
    with fits.open(parts[0]) as h:
        it = h["INT_TIMES"].data
        i0, i1 = int(h[0].header["INTSTART"]), int(h[0].header["INTEND"])
    sel = (it["integration_number"] >= i0) & (it["integration_number"] <= i1)
    t = np.array(it["int_mid_BJD_TDB"][sel], dtype=np.float64)
    p = cache["p"]
    u = (1 - batman.TransitModel(p, t).light_curve(p)) / p.rp**2
    ng = before.shape[1]
    diff = before - after
    print("integrations", before.shape[0], "u max", u.max(), "in-transit ints", int((u > 0.5).sum()))
    bright = star > np.percentile(star[star > 0], 99)
    i = int(np.argmax(u))
    for g in range(ng):
        pred = (u[i] * dep)[None, :] * star * (tf + g * tg)
        r = diff[i, g][bright] / pred[bright]
        print(f"group {g}: measured/predicted at the brightest 1% pixels, mid-transit integration: median {np.median(r):.4f}"
              f", mean {np.mean(r):.4f}; predicted DN median {np.median(pred[bright]):.2f}")
    oot = u < 1e-9
    print("out of transit: mean change", diff[oot].mean(), "max |change|", np.abs(diff[oot]).max())
    tot_pred = sum(((u * 1)[:, None, None] * (dep[None, None, :] * star[None])).sum() * (tf + g * tg) for g in range(ng))
    print("total removed DN / predicted:", diff.sum() / tot_pred)
    if zb is not None:
        print("zeroframe total removed / predicted:", (zb - za).sum() / ((u[:, None, None] * dep[None, None, :] * star[None]).sum() * float(fits.getheader(parts[0])["TFRAME"])))


if __name__ == "__main__":
    main()
