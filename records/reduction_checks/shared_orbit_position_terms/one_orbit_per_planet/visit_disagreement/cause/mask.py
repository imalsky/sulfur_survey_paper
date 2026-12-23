"""WASP-107b with 20 minutes masked where Murphy et al. 2025 place spot crossings: rise of chi-square against fakes, and the change of the depths.

    mask.py WASP-107b OUT_DIR NSHIFT SEED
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



import json, copy
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 0
half = lambda k: D[0]["per"] * 1440 / (2 * np.pi) * np.arcsin(np.sqrt((1 + k) ** 2 - jt["b"] ** 2) / jt["a"] / np.sqrt(1 - (jt["b"] / jt["a"]) ** 2))
rp = float(np.mean(jt["rp"]))
T1, T2 = half(rp), half(-rp)
vis = list(dict.fromkeys(d["v"] for d in D))
S_, G_ = "WASP-107b_SOSS", "WASP-107b_G395H"
t2, t3 = (-T2 - 10, -T2 + 10), (T2 - 10, T2 + 10)  # 20 min on the contact points where Murphy et al. 2025 place the crossings
CUT = {"none": [], "SOSS T3": [(S_, *t3)], "SOSS T2+T3": [(S_, *t2), (S_, *t3)], "SOSS T3, G395H T3": [(S_, *t3), (G_, *t3)], "all three": [(S_, *t2), (S_, *t3), (G_, *t3)]}


def cut(ws, cs):
    out = []
    for w in ws:
        m = (w.t - jt["t0"][w.d["v"]]) * 1440
        g = np.ones(len(m), bool)
        for v, a, b in cs:
            g &= (w.d["v"] != v) | (m < a) | (m >= b)
        if not g.all():
            k = copy.copy(w)
            k.t, k.f, k.e, k.B = w.t[g], w.f[g], w.e[g], w.B[:, g]
            k.m = batman.TransitModel(w.q, k.t)
            w = k
        out.append(w)
    return out


both = lambda ws: [rise(ws), rise(ws, free_u=True)]
out = {"contacts": [T1, T2], "real": {k: both(cut(W, c)) for k, c in CUT.items()}, "fake": {k: [] for k in CUT}, "npts": {k: int(sum(len(w.t) for w in cut(W, c))) for k, c in CUT.items()}}
if SEED == 0:
    ref = None
    for lab, cs in CUT.items():
        ws = [copy.copy(w) for w in cut(W, cs)]
        for w in ws:
            w.scale = w.scale * w.beta
        j = joint(ws)
        print(f"MASK {lab:18s} a {j['a']:.3f} b {j['b']:.3f} T14 {t14(j['a'], j['b'], j['rp'][0], D[0]['per']):.0f} s", flush=True)
        for i, d in enumerate(D):
            x = dict(d)
            x["mask"] = np.array(d["mask"], bool).copy()
            m = (d["time"] - jt["t0"][d["v"]]) * 1440
            for v, a, b in cs:
                if v == d["v"]:
                    x["mask"][:, (m >= a) & (m < b)] = True
            dep, err = bins(x, orb(d, j))[:2]
            out.setdefault("spec", {}).setdefault(lab, []).append([dep.tolist(), err.tolist()])
            r = np.array(out["spec"]["none"][i])
            dd = dep - r[0]
            wv = np.asarray(d["wave"], float)
            c = np.polyfit(wv, dd, 1, w=1 / err)
            print(f"   {d['v']:17s} {d['det']:8s} depth change mean {np.average(dd, weights=err**-2.0):+6.1f} slope {c[0]:+6.1f} ppm/um, rms about line {np.std(dd - np.polyval(c, wv)):.1f}, max |change|/err {np.max(np.abs(dd) / err):.2f}, err ratio {np.median(err / r[1]):.2f}", flush=True)
rng = np.random.default_rng(100 + SEED)
FW = [dict(d, steps=[], r1=None, wr1=None) for d in D]
res0 = [w.fr["res"] * w.scale for w in W]
base = [curve(d, w.t, jt["t0"][d["v"]], jt["rp"][i], ut[i]) for i, (d, w) in enumerate(zip(D, W))]
for n in range(N):
    frac = {v: rng.random() for v in vis}
    ws = []
    for i, (d, w) in enumerate(zip(D, W)):
        k = White(FW[i])
        k.e, k.f, k.scale = w.e, base[i] + np.roll(res0[i], int(frac[d["v"]] * len(res0[i]))) * w.e, w.scale
        ws.append(k)
    for lab, c in CUT.items():
        out["fake"][lab].append(both(cut(ws, c)))
    json.dump(out, open(f"{sys.argv[2]}/{planet}_{SEED}.json", "w"))
