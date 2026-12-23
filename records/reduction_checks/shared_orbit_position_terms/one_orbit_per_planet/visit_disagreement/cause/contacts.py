"""Rise of chi-square from separate orbits to one, with one contact cut out of one visit, real data against one-orbit fakes cut the same way.

    contacts.py PLANET OUT_DIR NSHIFT SEED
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
CUT = {"none": None}
for v in vis:
    CUT[f"{v} ingress"] = (v, -T1 - 3, -T2 + 3)
    CUT[f"{v} egress"] = (v, T2 - 3, T1 + 3)


def cut(ws, c):
    if c is None:
        return ws
    out = []
    for w in ws:
        if w.d["v"] == c[0]:
            m = (w.t - jt["t0"][w.d["v"]]) * 1440
            g = (m < c[1]) | (m >= c[2])
            k = copy.copy(w)
            k.t, k.f, k.e, k.B = w.t[g], w.f[g], w.e[g], w.B[:, g]
            k.m = batman.TransitModel(w.q, k.t)
            w = k
        out.append(w)
    return out


both = lambda ws: [rise(ws), rise(ws, free_u=True)]
out = {"contacts": [T1, T2], "real": {k: both(cut(W, c)) for k, c in CUT.items()}, "fake": {k: [] for k in CUT}, "npts": {k: int(sum(len(w.t) for w in cut(W, c))) for k, c in CUT.items()}}
if SEED == 0:
    jj = joint(W, free_u=True)
    r = np.split(np.asarray(jj["res"], float), np.cumsum([len(w.t) for w in W])[:-1]) if np.ndim(jj["res"]) == 1 else jj["res"]
    for w, x in zip(W, r):
        m = (w.t - jj["t0"][w.d["v"]]) * 1440
        x = np.asarray(x, float) * w.e * w.scale * 1e6
        for a, b, lab in ((-T1, -T2, "ingress"), (T2, T1, "egress")):
            e = np.arange(a - 8, b + 8, 4)
            print("RES", w.d["v"], w.d["det"], lab, " ".join(f"{q:+.0f}:{np.mean(x[(m >= q) & (m < q + 4)]):+.0f}" for q in e if ((m >= q) & (m < q + 4)).any()))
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
