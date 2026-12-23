"""Is the disagreement between a planet's visits more than one orbit, slow noise and the star's own limb darkening give?

    visit_disagreement.py PLANET OUT_DIR [NSHIFT]

Statistic: the rise of chi-square from one orbit per detector to one per planet, measured on the real curves and on fakes made as in depth_error.py.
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


FW=[dict(d,steps=[],r1=None,wr1=None) for d in D]
rng = np.random.default_rng(1)
rows = []
res0 = [(w.fr["res"] * w.scale) for w in W]  # residuals over the pipeline errors
base = [curve(d, w.t, jt["t0"][d["v"]], jt["rp"][i], ut[i]) for i, (d, w) in enumerate(zip(D, W))]
def rise(ws, **kw):
    return joint(ws, **kw)["chi2"] - sum(joint([k], **kw)["chi2"] for k in ws)


real = (rise(W), rise(W, free_u=True))
g = dict(wrong=[], right=[], free=[])
for n in range(N):
    frac = {v: rng.random() for v, _ in VISITS[planet]}  # one lag per visit keeps the noise its detectors share
    sh = [int(frac[d['v']] * len(r)) for d, r in zip(D, res0)]
    for ld in ("wrong", "right"):
        ws = []
        for i, (d, w) in enumerate(zip(D, W)):
            k = White(FW[i])
            fb = base[i] if ld == "wrong" else curve(d, w.t, jt["t0"][d["v"]], jt["rp"][i], w.u)
            k.e, k.f, k.scale = w.e, fb + np.roll(res0[i], sh[i]) * w.e, w.scale
            ws.append(k)
        g[ld].append(rise(ws))
        if ld == "wrong":
            g["free"].append(rise(ws, free_u=True))
            rows.append([t14(j["a"], j["b"], j["rp"][0], D[0]["per"]) for j in (joint([k]) for k in ws)])
q = lambda x: np.round(np.percentile(x, [5, 50, 95]), 1)
print(f"{planet}: real rise fixed LD {real[0]:.1f}, free {real[1]:.1f} | one orbit + slow noise + star's own LD: fixed {q(g['wrong'])} P(>=real) {np.mean(np.array(g['wrong']) >= real[0]):.2f}; "
      f"free {q(g['free'])} P {np.mean(np.array(g['free']) >= real[1]):.2f} | one orbit + slow noise, right LD {q(g['right'])} P {np.mean(np.array(g['right']) >= real[0]):.2f}")
T = np.array(rows)
for i, w in enumerate(W):
    print(f"   {w.d['v']} {w.d['det']} T14 real {t14(w.own['a'], w.own['b'], w.own['rp'][0], w.d['per']):.1f} one-orbit {T[:, i].mean():.1f} +- {T[:, i].std():.1f}")
