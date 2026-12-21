"""WASP-15b: show on Kirk et al. 2025's published R100 light curves (Zenodo 14779026, Eureka_r1) what in their
post-transit baseline (the last 165 of 685 integrations, where their images carry no cosmic-ray flags) makes the
-28 (NRS1) and -51 (NRS2) ppm remainders.

1. Ratio of their light curve to ours, same bins and integrations, each normalised to its pre-transit median:
   channel-weighted mean in the pre-transit, in-transit, post-transit-before-520 and the last-165 windows.
   errors_found.md item 1 predicts the last 165 brighter by 53 +- 4 (NRS1) and 148 +- 15 ppm (NRS2).
2. Their published residuals: fraction of points beyond +3 and -3 sigma (per-channel robust sigma) before and after
   integration 520 (cosmic rays add flux: a positive tail).
3. Repair: their light curves with a free step at integration 520 (their orbit, their coefficients), and their
   light curves divided by the measured per-channel ratio step; depth change against T1 (their LCs, their recipe).
   Then ours (their orbit+LD) minus the repaired theirs: the remainder that is left.
usage: wasp15b_post.py DET
"""
import sys

import h5py
import numpy as np

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/depth_offsets")
import lib as L  # noqa: E402
import run_wasp15b as W  # noqa: E402


def wstat(x, w):
    m = np.sum(w * x) / np.sum(w)
    return m, np.sqrt(np.sum(w * (x - m) ** 2) / np.sum(w) / (len(x) - 1))


def main():
    det = sys.argv[1]
    D = det.upper()
    KO = W.KOS[det]
    v = L.our_visit("WASP-15b", det)
    with h5py.File(W.REC) as h:
        t = np.array(h[f"{D}_time"])
        i, g = np.arange(t.size), np.isfinite(t)
        t = np.interp(i, i[g], t[g])
        lc, le = np.array(h[f"{D}_light_curves"]), np.array(h[f"{D}_light_curves_err"])
        res = np.array(h[f"{D}_residuals(ppm)"])
        wl = np.array(h[f"{D}_wavelengths(micron)"])
    idx = [int(np.argmin(np.abs(wl - w))) for w in v["wave"]]
    kld = np.loadtxt(f"{W.OUT}/{det}_their_ld.csv", delimiter=",")
    n = t.size
    if v["time"].size != n:
        raise ValueError(f"integrations differ {v['time'].size} {n}")
    print(f"WASP-15b {det}: {len(idx)} bins, {n} integrations; max |t_theirs - t_ours| {np.max(np.abs(t - v['time']))*86400:.1f} s")
    # transit window from their orbit
    import batman
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = KO["t0"], KO["per"], KO["a"], KO["inc"], 0, 90, "quadratic", [0.1, 0.1], 0.1
    intr = batman.TransitModel(q, t).light_curve(q) < 1
    first, last = np.argmax(intr), n - 1 - np.argmax(intr[::-1])
    win = {"pre (0-first-1)": np.arange(0, first), "in transit": np.arange(first, last + 1),
           "post (last+1-684)": np.arange(last + 1, n)}
    print(f"  transit integrations {first}-{last}")
    ours = v["flux"] / np.nanmedian(np.where(v["mask"], np.nan, v["flux"])[:, :first], axis=1)[:, None]
    ours = np.where(v["mask"], np.nan, ours)
    lz = np.where(lc[idx] == 0, np.nan, lc[idx])  # their 24 dropped integrations are zeros (NaN times)
    th = lz / np.nanmedian(lz[:, :first], axis=1)[:, None]
    ratio = th / ours - 1
    wch = 1 / np.nanmedian(le[idx], axis=1) ** 2
    print("  1. their/ours - 1 (ppm), channel-weighted; per window mean +- error of the channel mean:")
    step = {}
    for k, ix in win.items():
        per = np.nanmedian(ratio[:, ix], axis=1) * 1e6
        permean = np.nanmean(ratio[:, ix], axis=1) * 1e6
        m, e = wstat(per, wch)
        step[k] = per
        step["mean " + k] = permean
        mm, me = wstat(permean, wch)
        print(f"     {k:22s} median {m:+8.1f} +- {e:5.1f}   mean {mm:+8.1f} +- {me:5.1f}")
    jump = step["post (last+1-684)"] - step["pre (0-first-1)"]
    m, e = wstat(jump, wch)
    print(f"     post minus pre: {m:+.1f} +- {e:.1f} ppm (errors_found item 1 predicts +53 +- 4 NRS1, +148 +- 15 NRS2)")
    # integration-by-integration common mode around 520
    cm = np.nanmedian(ratio, axis=0) * 1e6
    for a, b in ((0, 100), (100, first), (first, 370), (370, last + 1), (last + 1, 600), (600, n)):
        print(f"     ints {a:3d}-{b-1:3d}: channel-median ratio, window mean {np.mean(cm[a:b]):+7.1f} ppm (sd/sqrt(n) {np.std(cm[a:b])/np.sqrt(b-a):.1f})")
    print("  2. their published residuals: fraction beyond +3 / -3 robust sigma (per channel), mean over channels:")
    r = res[idx]
    s = 1.4826 * np.median(np.abs(r - np.median(r, axis=1)[:, None]), axis=1)[:, None]
    z = r / s
    for k, ix in (("ints 0-519", np.arange(0, 520)), ("ints 520-684", np.arange(520, n)), ("pre-transit", np.arange(0, first)), ("in-transit", np.arange(first, last + 1)), ("post-transit", np.arange(last + 1, n))):
        print(f"     {k:14s} +3: {np.mean(z[:, ix] > 3)*100:.3f} %   -3: {np.mean(z[:, ix] < -3)*100:.3f} %   "
              f"mean residual {np.mean(r[:, ix]):+.1f} ppm   skew {np.mean(((z[:, ix]-z[:, ix].mean())**3)):+.3f}")
    nm = np.zeros_like(lc[idx], dtype=bool)
    t520 = 0.5 * (t[519] + t[520])
    d_T1 = L.fit_all(t, lc[idx], le[idx], nm, KO, kld)[0]
    d_step = L.fit_all(t, lc[idx], le[idx], nm, KO, kld, steps=[t520])[0]
    corr = lc[idx].copy()
    corr[:, 520:] /= (1 + jump[:, None] / 1e6)  # the measured post-minus-pre ratio, removed from the last 165
    d_corr = L.fit_all(t, corr, le[idx], nm, KO, kld)[0]
    jm = step["mean post (last+1-684)"] - step["mean pre (0-first-1)"]
    corr2 = lc[idx].copy()
    corr2[:, last + 1:] /= (1 + jm[:, None] / 1e6)  # the mean (hits included) post-minus-pre ratio, after egress
    d_corr2 = L.fit_all(t, corr2, le[idx], nm, KO, kld)[0]
    m2, e2 = wstat(jm, wch)
    print(f"     mean-based post minus pre: {m2:+.1f} +- {e2:.1f} ppm")
    a = (v["time"], v["flux"], v["err"], v["mask"])
    d_4 = L.fit_all(*a, KO, kld, steps=v["steps"], ramp=v["ramp"], clip=v["clip"])[0]
    d_4s = L.fit_all(*a, KO, kld, steps=list(v["steps"]) + [t520], ramp=v["ramp"], clip=v["clip"])[0]
    eo, ep = v["e_ours"], v["e_pub"]
    print("  3. depth changes (pass-bar weighted, ppm):")
    for name, d, base in (("their LCs + free step at 520, minus T1", d_step, d_T1),
                          ("their LCs / measured ratio step, minus T1", d_corr, d_T1),
                          ("ours + free step at 520, minus ours (rung 4)", d_4s, d_4),
                          ("ours (rung 4) minus T1  [the remainder]", d_4, d_T1),
                          ("ours (rung 4) minus their LCs / ratio step", d_4, d_corr),
                          ("their LCs / mean ratio step after egress, minus T1", d_corr2, d_T1),
                          ("ours (rung 4) minus their LCs / mean ratio step", d_4, d_corr2),
                          ("ours + step minus their LCs + step", d_4s, d_step)):
        dm, de = L.delta(d, base, eo, ep)
        print(f"     {name:48s} {dm:+7.1f} +- {de:4.1f}")


if __name__ == "__main__" and len(sys.argv) == 2:
    main()


def clip_test(det):
    """4. Remove the positive outliers: points beyond k robust sigma of a 21-point running median, on both sets of
    light curves alike (k = 5, 4, 3), then their recipe on both; depth change of theirs and ours, and ours minus
    theirs. Also: the mean (not median) of their/ours - 1 after the transit minus before, with and without the clip."""
    from scipy.ndimage import median_filter
    D = det.upper()
    KO = W.KOS[det]
    v = L.our_visit("WASP-15b", det)
    with h5py.File(W.REC) as h:
        t = np.array(h[f"{D}_time"])
        i, g = np.arange(t.size), np.isfinite(t)
        t = np.interp(i, i[g], t[g])
        lc, le = np.array(h[f"{D}_light_curves"]), np.array(h[f"{D}_light_curves_err"])
        wl = np.array(h[f"{D}_wavelengths(micron)"])
    idx = [int(np.argmin(np.abs(wl - w))) for w in v["wave"]]
    lc, le = lc[idx], le[idx]
    kld = np.loadtxt(f"{W.OUT}/{det}_their_ld.csv", delimiter=",")
    of = np.where(v["mask"] | (v["flux"] == 0), np.nan, v["flux"])

    def z(f):
        f = np.where(f == 0, np.nan, f)
        g = np.where(np.isfinite(f), f, np.nanmedian(f))
        r = g - median_filter(g, size=21, mode="nearest")
        return r / (1.4826 * np.median(np.abs(r - np.median(r))))

    zt = np.array([z(f) for f in lc])
    zo = np.array([z(f) for f in of])
    eo, ep = v["e_ours"], v["e_pub"]
    nm = np.zeros_like(lc, dtype=bool)
    T1 = L.fit_all(t, lc, le, nm, KO, kld)[0]
    R4 = L.fit_all(v["time"], v["flux"], v["err"], v["mask"], KO, kld, steps=v["steps"], ramp=v["ramp"], clip=v["clip"])[0]
    pre, post = np.arange(0, 205), np.arange(537, t.size)
    print(f"WASP-15b {det} 4. outlier clip on both (running median 21, robust sigma):")
    for k in (None, 5, 4, 3):
        mt = nm if k is None else zt > k
        mo = v["mask"] if k is None else (v["mask"] | (zo > k))
        if k is None:
            dT, dO = T1, R4
        else:
            dT = L.fit_all(t, lc, le, mt, KO, kld)[0]
            dO = L.fit_all(v["time"], v["flux"], v["err"], mo, KO, kld, steps=v["steps"], ramp=v["ramp"], clip=v["clip"])[0]
        tn = np.where(mt | (lc == 0), np.nan, lc)  # their 24 dropped integrations are zeros (NaN times)
        on = np.where(mo, np.nan, of)
        tn = tn / np.nanmean(tn[:, pre], axis=1)[:, None]
        on = on / np.nanmean(on[:, pre], axis=1)[:, None]
        rr = (np.nanmean(tn[:, post], axis=1) - np.nanmean(on[:, post], axis=1)) * 1e6
        npost_t = int(mt[:, 520:].sum()) if k else 0
        npre_t = int(mt[:, :520].sum()) if k else 0
        a, ae = L.delta(dT, T1, eo, ep)
        b, be = L.delta(dO, R4, eo, ep)
        c, ce = L.delta(dO, dT, eo, ep)
        print(f"   k={k}: clipped theirs {npre_t} (ints 0-519) / {npost_t} (520-684); ours {int(mo.sum()) - int(v['mask'].sum()) if k else 0}; "
              f"mean post-transit brightness theirs-ours (pre-normalised) {np.mean(rr):+.1f} +- {np.std(rr)/np.sqrt(len(rr)):.1f} ppm; "
              f"theirs moves {a:+.1f} +- {ae:.1f}, ours {b:+.1f} +- {be:.1f}; ours minus theirs {c:+.1f} +- {ce:.1f}")


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[2] == "clip":
    clip_test(sys.argv[1])
