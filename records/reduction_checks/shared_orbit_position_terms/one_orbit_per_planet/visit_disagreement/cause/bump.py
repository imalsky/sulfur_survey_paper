"""Add one Gaussian bump (own height per detector) to a visit and scan its time, all visits sharing one orbit, limb darkening free.

    bump.py PLANET OUT_DIR 0 VISIT
"""
import sys
SRC = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/shared_orbit_position_terms/run_planet.py"
code = open(SRC).read()
exec(compile(code[:code.index("\nD = [load(")], SRC, "exec"))
N = int(sys.argv[3]) if len(sys.argv) > 3 else 40
DAY = 86400.0


def t14(a, b, rp, per):
    s = np.sqrt(max((1 + rp) ** 2 - b * b, 0.0)) / a / np.sqrt(1 - (b / a) ** 2)
    return per / np.pi * np.arcsin(min(s, 1.0)) * DAY


D = [load(v, det) for v, dets in VISITS[planet] for det in dets.split()]
W = []
for d in D:
    d["regs_std"] = []
    w = White(d)
    own = joint([w])
    w.scale = np.sqrt(own["chi2"] / (len(w.t) - 4 - len(w.B)))
    own = joint([w])
    fr = joint([w], free_u=True)
    w.beta, w.own, w.fr = beta(w, own["res"]), own, fr
    W.append(w)
    p = d["per"]
    print(f"T14 {d['v']:17s} {d['det']:8s} wave {np.median(d['wave']) if np.ndim(d['wave']) else 0:.2f} fixed {t14(own['a'], own['b'], own['rp'][0], p):9.1f} "
          f"free {t14(fr['a'], fr['b'], fr['rp'][0], p):9.1f} s | u fixed {np.round(w.u, 3)} free {np.round(fr['u'][0], 3)} | chi2 drop {own['chi2'] - fr['chi2']:.1f} beta {w.beta:.2f}", flush=True)
jt = joint(W, free_u=True)
jx = joint(W)
print(f"truth a {jt['a']:.4f} b {jt['b']:.4f}; real joint fixed a {jx['a']:.4f} b {jx['b']:.4f}")
at, bt, ut = jt["a"], jt["b"], jt["u"]


def curve(d, t, t0, rp, u):
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = t0, d["per"], at, np.degrees(np.arccos(bt / at)), 0.0, 90.0, rp, "quadratic", list(u)
    return batman.TransitModel(q, t).light_curve(q)



CON = lambda j, k: None
def rise(ws, **kw):
    return joint(ws, **kw)["chi2"] - sum(joint([k], **kw)["chi2"] for k in ws)



vis = sys.argv[4]
r0 = rise(W, free_u=True)
c0 = joint(W, free_u=True)["chi2"]
idx = [i for i, w in enumerate(W) if w.d["v"] == vis]
B0 = {i: W[i].B for i in idx}
tm = jt["t0"][vis]
m0 = (W[idx[0]].t - tm) * 1440
for fwhm in (10.0, 20.0):
    for c in np.arange(m0.min() + fwhm / 2, m0.max() - fwhm / 2, 5.0):
        for i in idx:
            m = (W[i].t - tm) * 1440
            W[i].B = np.vstack([B0[i], np.exp(-4 * np.log(2) * ((m - c) / fwhm) ** 2)])
        j = joint(W, free_u=True)
        amp = []
        for k, i in enumerate(idx):  # heights: linear solve at the best orbit
            w = W[i]
            w.res(j["a"], j["b"], j["t0"][vis], j["rp"][i], j["u"][i])
            A = (w.m.light_curve(w.q) * w.B / w.e).T
            cf = np.linalg.lstsq(A, w.f / w.e, rcond=None)[0]
            amp += [cf[-1] / cf[0] * 1e6, np.sqrt(np.linalg.inv(A.T @ A)[-1, -1]) / cf[0] * w.scale * w.beta * 1e6]
        rr = j["chi2"] - sum(joint([w], free_u=True)["chi2"] for w in W)
        print(f"{fwhm:.0f} {c:+.1f} drop {c0 - j['chi2']:.1f} leftover {rr:.1f} T14 {t14(j['a'], j['b'], j['rp'][0], D[0]['per']):.0f} heights " + " ".join(f"{x:+.0f}" for x in amp), flush=True)
        for i in idx:
            W[i].B = B0[i]
