"""Split ours-minus-published for a record that ships its Eureka! R100 light curves and transit models.

The record's orbit is recovered by fitting its own noiseless transit model of one channel with orbit, rp, u1, u2
free; its per-channel quadratic coefficients by fitting each transit model with that orbit. Rungs on our light
curves: their orbit, their LD, both; and their light curves with their recipe and with ours.
usage: run_bowie.py TARGET DET RECORD_H5 PERIOD T0_GUESS OUTDIR
"""

import sys

import batman
import h5py
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L  # noqa: E402


def tmodel(t, o, rp, u):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark, q.u, q.rp = o["t0"], o["per"], o["a"], o["inc"], 0, 90, "quadratic", list(u), rp
    return batman.TransitModel(q, t).light_curve(q)


def recover(t, model, per, o0):
    def r(p):
        return tmodel(t, dict(t0=p[5], per=per, a=p[3], inc=p[4]), p[0], p[1:3]) - model

    best = None
    for a0 in (o0["a"] * 0.95, o0["a"], o0["a"] * 1.05):
        s = least_squares(r, [np.sqrt(max(1 - model.min(), 1e-4)), 0.1, 0.2, a0, o0["inc"], o0["t0"]],
                          x_scale=[1e-3, 1e-2, 1e-2, 1e-2, 1e-2, 1e-5], xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if best is None or s.cost < best.cost:
            best = s
    return dict(t0=best.x[5], per=per, a=best.x[3], inc=best.x[4]), np.abs(best.fun).max()


def recover_ld(t, model, o):
    s = least_squares(lambda p: tmodel(t, o, p[0], p[1:]) - model, [np.sqrt(max(1 - model.min(), 1e-4)), 0.1, 0.2],
                      x_scale=[1e-3, 1e-2, 1e-2], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return s.x, np.abs(s.fun).max()


def main():
    target, det, rec, per, out = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[6]
    D = det.upper()
    v = L.our_visit(target, det)
    with h5py.File(rec) as h:
        t = np.array(h[f"{D}_time"], dtype=float)
        i, g = np.arange(t.size), np.isfinite(t)
        t = np.interp(i, i[g], t[g])
        lc, le = np.array(h[f"{D}_light_curves"], dtype=float), np.array(h[f"{D}_light_curves_err"], dtype=float)
        tm = np.array(h[f"{D}_transit_models"], dtype=float)
        wl = np.array(h[f"{D}_wavelengths(micron)"], dtype=float)
    idx = [int(np.argmin(np.abs(wl - w))) for w in v["wave"]]
    if max(abs(wl[idx] - v["wave"])) > 2e-4:
        raise ValueError(f"bins do not match: {max(abs(wl[idx] - v['wave']))}")
    if np.median(t) < 2400000:
        toff = 0.0
    else:
        toff = 2400000.5
    t = t - toff
    o0 = dict(v["orbit"], t0=float(sys.argv[5]) if sys.argv[5] != "-" else v["orbit"]["t0"])
    ko, res = recover(t, tm[idx[len(idx) // 2]], per, o0)
    rec_ld = [recover_ld(t, tm[k], ko) for k in idx]
    kld = np.array([r[0][1:] for r in rec_ld])
    krp2 = np.array([r[0][0] ** 2 for r in rec_ld])
    print(f"{target} {det}: {len(idx)} bins; table offset {v['offset_table']:+.1f}; orbit recovery resid {res:.1e}; "
          f"LD recovery resid max {max(r[1] for r in rec_ld):.1e}")
    print(f"  recovered rp^2 minus pass-bar reference: mean {np.mean(krp2 - v['d_pub'])*1e6:+.2f}, max |.| "
          f"{np.abs(krp2 - v['d_pub']).max()*1e6:.2f} ppm")
    print(f"  our orbit   a {v['orbit']['a']:.4f} inc {v['orbit']['inc']:.4f} t0 {v['orbit']['t0']:.6f}")
    print(f"  their orbit a {ko['a']:.4f} inc {ko['inc']:.4f} t0 {ko['t0']:.6f}")
    print(f"  LD ours-theirs median du1 {np.median(v['ld'][:,0]-kld[:,0]):+.4f} du2 {np.median(v['ld'][:,1]-kld[:,1]):+.4f}")
    kw = dict(steps=v["steps"], ramp=v["ramp"], clip=v["clip"])
    a = (v["time"], v["flux"], v["err"], v["mask"])
    rows = {"0 production emcee": v["d_emcee"]}
    rows["1 ours: our orbit, our LD"] = L.fit_all(*a, v["orbit"], v["ld"], **kw)[0]
    rows["2 ours: their orbit, our LD"] = L.fit_all(*a, ko, v["ld"], **kw)[0]
    rows["3 ours: our orbit, their LD"] = L.fit_all(*a, v["orbit"], kld, **kw)[0]
    rows["4 ours: their orbit, their LD"] = L.fit_all(*a, ko, kld, **kw)[0]
    nm = np.zeros_like(lc[idx], dtype=bool)
    rows["T1 their LCs: their orbit, their LD"] = L.fit_all(t, lc[idx], le[idx], nm, ko, kld)[0]
    rows["T2 their LCs: our orbit, our LD"] = L.fit_all(t, lc[idx], le[idx], nm, v["orbit"], v["ld"])[0]
    eo, ep, dp = v["e_ours"], v["e_pub"], v["d_pub"]
    print(f"  {'rung':40s} offset vs table (ppm)   change vs rung 1 (ppm)")
    for k, d in rows.items():
        off, oe = L.bar_offset(d, eo, dp, ep)
        dm, de = L.delta(d, rows["1 ours: our orbit, our LD"], eo, ep)
        print(f"  {k:40s} {off:+8.1f} +- {oe:4.1f}       {dm:+8.1f} +- {de:4.1f}")
    dd, de = L.delta(rows["4 ours: their orbit, their LD"], rows["T1 their LCs: their orbit, their LD"], eo, ep)
    print(f"  light curves (rung 4 minus T1): {dd:+.1f} +- {de:.1f} ppm")
    print(f"  median per-bin (production - pub) {np.median(v['d_emcee'] - dp) * 1e6:+.1f} ppm")
    np.savetxt(f"{out}/{target}_{det}_their_ld.csv", kld, delimiter=",", header="u1,u2 recovered")


if __name__ == "__main__":
    main()
