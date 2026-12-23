"""Depth errors of known planets fitted with one orbit per visit or one per planet, when the star's limb darkening is not our fixed model's.

    depth_error.py PLANET OUT_DIR [NSHIFT]

Truth: one orbit (joint fit, free limb darkening), the limb darkening each white light curve prefers when it is free (the same change added to
every bin), the production depths. "right" uses our fixed limb darkening as the truth. Noise: each white light curve's own residuals, shifted in
time by one lag per visit. Each fake planet is fitted with our fixed limb darkening, light curves weighted by their slow noise (beta), and the
noiseless bins are refitted at that orbit. A rule wins if its rms error in slope and in mean depth is smaller; under 10 % is a tie.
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


# noiseless bins, refitted exactly at every orbit
FW, FL = [], {}
for i, d in enumerate(D):
    FW.append(dict(d, steps=[], r1=None, wr1=None))
    for ld, du in (("wrong", ut[i] - W[i].u), ("right", 0.0)):
        FL[i, ld] = np.array([curve(d, d["time"], jt["t0"][d["v"]], np.sqrt(d["prod"][k] / 1e6) if np.isfinite(d["prod"][k]) else 0.1, d["ld"][k] + du)
                              for k in range(len(d["flux"]))])
x = [(d["lo"] + d["hi"]) / 2 for d in D]


def summary(i, err):
    e = D[i]["perr"]
    g = np.isfinite(err) & np.isfinite(e)
    w = 1 / e[g] ** 2
    X = np.stack([np.ones(g.sum()), x[i][g] - (w * x[i][g]).sum() / w.sum()], 1)
    c = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * err[g]))
    return c[0], c[1]


rng = np.random.default_rng(1)
rows = []
res0 = [(w.fr["res"] * w.scale) for w in W]  # residuals over the pipeline errors
base = [curve(d, w.t, jt["t0"][d["v"]], jt["rp"][i], ut[i]) for i, (d, w) in enumerate(zip(D, W))]
vis0 = [v for v, _ in VISITS[planet]]
for n in range(N):
    frac = {v: rng.random() for v in vis0}  # one lag per visit keeps the noise its detectors share
    for ld in ("wrong", "right"):
        ws = []
        for i, (d, w) in enumerate(zip(D, W)):
            k = White(FW[i])
            fb = base[i] if ld == "wrong" else curve(d, w.t, jt["t0"][d["v"]], jt["rp"][i], w.u)
            k.e, k.scale, k.beta = w.e, w.scale * w.beta, w.beta
            k.f = fb + np.roll(res0[i], int(frac[d["v"]] * len(res0[i]))) * w.e
            ws.append(k)
        vis = {v: joint([k for k in ws if k.d["v"] == v]) for v in vis0}
        al = joint(ws)
        use = [k for k in ws if k.d["det"] != "order2"]
        no2 = joint(use) if len(use) < len(ws) else al
        for i, d in enumerate(D):
            for tag, j in (("visit", vis[d["v"]]), ("planet", al), ("planet_no_order2", no2)):
                err = bins(FW[i], orb(d, j), flux=FL[i, ld])[0] - d["prod"]
                m, s = summary(i, err)
                rows.append(dict(planet=planet, visit=d["v"], det=d["det"], n=n, ld=ld, rule=tag, mean=m, slope=s, a=j["a"], b=j["b"]))
    pd.DataFrame(rows).to_csv(f"{out}/{planet}.csv", index=False)
print("DONE", planet)
