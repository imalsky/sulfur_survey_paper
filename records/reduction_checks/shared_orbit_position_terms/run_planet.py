"""One planet: white-light orbits (own, per visit, per planet), refits of every R=100 bin, position terms, limb-darkening transfer.

    run_planet.py PLANET OUT_DIR      (Eureka! Python -B -E -s; products are read only)

Channel fits use the survey's own robustness fitter (records/reduction_checks/robustness/nirspec_a/rlib.py, fit_channel): batman
quadratic x (line [+ step] [+ position terms]). An exponential ramp enters as a linear term with its rate held at the production
median of the bin. White-light fits here solve the linear baseline exactly and vary a/R*, b, t0 and Rp/R*.
"""
import glob
import json
import sys

import batman
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROB = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/robustness/"
LDG = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/ld_grids/"
for q in ("nirspec_a", "nircam", "soss"):
    sys.path.insert(0, ROB + q)
import rb
import rlib
import rob

VISITS = {
    "WASP-39b": [("WASP-39b", "nrs1 nrs2"), ("WASP-39b_F322W2", "nrcalong"), ("WASP-39b_SOSS", "order1 order2")],
    "HAT-P-26b": [("HAT-P-26b", "nrs1 nrs2")], "WASP-15b": [("WASP-15b", "nrs1 nrs2")], "HAT-P-30b": [("HAT-P-30b", "nrs1 nrs2")],
    "HAT-P-1b": [("HAT-P-1b", "nrs1 nrs2")], "NGTS-2b": [("NGTS-2b", "nrs1 nrs2")],
    "TOI-1130b": [("TOI-1130b", "nrs1 nrs2"), ("TOI-1130b_SOSS", "order1 order2")],
    "WASP-96b": [("WASP-96b", "nrs1 nrs2"), ("WASP-96b_SOSS", "order1 order2")],
    "WASP-166b": [("WASP-166b", "nrs1"), ("WASP-166b_SOSS", "order1")],
    "HAT-P-12b": [("HAT-P-12b", "nrs1"), ("HAT-P-12b_SOSS", "order1 order2")],
    "WASP-107b": [("WASP-107b_G395H", "nrs1 nrs2"), ("WASP-107b_F322W2", "nrcalong"), ("WASP-107b_F444W", "nrcalong"),
                  ("WASP-107b_SOSS", "order1 order2")],
    "HD189733b": [("HD189733b_F322W2", "nrcalong"), ("HD189733b_F444W", "nrcalong")],
    "HD209458b": [("HD209458b_F322W2", "nrcalong"), ("HD209458b_F444W", "nrcalong")],
    "WASP-80b": [("WASP-80b_F322W2", "nrcalong"), ("WASP-80b_F444W", "nrcalong")],
    "GJ3470b": [("GJ3470b_F322W2", "nrcalong"), ("GJ3470b_F444W", "nrcalong")],
}
BETA_MIN = (2, 5, 10, 15, 20, 30)
planet, out = sys.argv[1:3]


def load(v, det):
    """Return one detector's light curves in one layout, whatever the mode."""
    if det.startswith("nrs"):
        d = rlib.load_visit(v, det)
        d.update(prod=d["prod_depth"] * 1e6, perr=d["prod_err"] * 1e6, steps=d["step_times"], regs=[d["cy"], d["csy"]], r1=None, wr1=None)
        d["oj"] = json.loads((rlib.PROD / v / "orbit.json").read_text())["detectors"][det]
    elif det == "nrcalong":
        n = rob.load_visit(v)
        assert n["clips"] == n["wclips"], v
        c = rlib.read_lc(rlib.lc_path(v, det))
        dep, err = rob.production(n)
        d = dict(time=n["time"], flux=n["flux"], err=n["err"], mask=n["mask"], ld=n["ld"], lo=n["lo"], hi=n["hi"], wave=n["wave"], wflux=n["fw"],
                 werr=n["ew"], wmask=n["mw"], wld=n["ldw"], orbit=n["orbit"], clip=n["clips"], steps=[], prod=dep, perr=err,
                 regs=[c["cy"], c["csy"]], r1=None, wr1=None, oj=n["orbit_json"])
        if n["ramp"]:
            d["wr1"] = n["orbit_json"]["estimates"]["r1"]["median"]
            d["r1"] = np.zeros(len(dep))
            for f in glob.glob(str(rob.DATA / v / "nrcalong/Stage5_sci/chunk*/S5_*/ap*/S5_emcee_fitparams_ch*.csv")):
                d["r1"][int(f.rsplit("_ch", 1)[1].split(".")[0])] = pd.read_csv(f).set_index("Parameter").loc["r1", "50th"]
            assert np.all(d["r1"] > 0)
    else:
        s = rb.load(v, det)
        d = dict(time=s["time"], flux=s["flux"], err=s["err"], mask=s["mask"], ld=s["ld"], lo=s["lo"], hi=s["hi"], wave=s["wave"], wflux=s["fw"],
                 werr=s["ew"], wmask=s["mw"], wld=s["ldw"].reshape(-1, 2)[0], orbit=s["orbit"], clip=s["clip"], steps=s["steps_t"],
                 prod=s["rp_prod"] ** 2 * 1e6, perr=s["rp_prod"] * (s["rp_elo"] + s["rp_ehi"]) * 1e6, regs=[], r1=None, wr1=None, oj=s["orbit_json"])
    d["wflux"], d["werr"], d["wmask"] = (np.squeeze(d[k]) for k in ("wflux", "werr", "wmask"))
    d["wld"] = np.squeeze(d["wld"])
    d.update(v=v, det=det, per=d["orbit"]["per"])
    good = rlib.good_mask(d["time"], d["wflux"], d["werr"], d["wmask"], d["clip"])
    d["first"] = d["time"][np.argmax(rlib.good_mask(d["time"], np.ones(len(d["time"])), np.ones(len(d["time"])), np.zeros(len(d["time"]), bool), d["clip"]))]
    d["wgood"] = good
    return d


def ramp_term(d, r1):
    return [np.exp(-r1 * (d["time"] - d["first"]))] if r1 else []


def bins(d, orbit, ld=None, position=False, flux=None):
    """Fit every bin. Returns depth, error (ppm), chi2, points."""
    ld = d["ld"] if ld is None else ld
    o = []
    for k in range(len(d["flux"])):
        regs = ramp_term(d, d["r1"][k] if d["r1"] is not None else None) + (d["regs_std"] if position else [])
        r = rlib.fit_channel(d["time"], d["flux"][k] if flux is None else flux[k], d["err"][k], d["mask"][k], orbit, ld[k], steps=d["steps"],
                             clip=d["clip"], regs=regs or None)
        o.append((r[0] * 1e6, r[1] * 1e6, r[3], r[4]))
    return np.array(o).T


class White:
    """White light curve of one detector: residuals at (a, b, t0, rp, u) with the linear baseline solved."""

    def __init__(s, d, position=False, flux=None):
        g = d["wgood"]
        s.t, f, e = d["time"][g], (d["wflux"] if flux is None else flux)[g], d["werr"][g]
        s.f, s.e = f / np.median(f), e / np.median(f)
        x = s.t - s.t.mean()
        regs = ramp_term(d, d["wr1"]) + (d["regs_std"] if position else [])
        s.B = np.array([np.ones_like(x), x] + [(s.t >= q).astype(float) for q in d["steps"]] + [r[g] - r[g].mean() for r in regs])
        s.u, s.per, s.d, s.scale = d["wld"], d["per"], d, 1.0
        q = s.q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.rp, q.limb_dark, q.u = d["orbit"]["t0"], s.per, d["orbit"]["a"], d["orbit"]["inc"], 0.0, 90.0, 0.1, "quadratic", list(s.u)
        s.m = batman.TransitModel(q, s.t)

    def res(s, a, b, t0, rp, u=None):
        q = s.q
        q.a, q.inc, q.t0, q.rp, q.u = a, np.degrees(np.arccos(b / a)), t0, rp, list(s.u if u is None else u)
        A = (s.m.light_curve(q) * s.B / s.e).T
        c = np.linalg.lstsq(A, s.f / s.e, rcond=None)[0]
        return (s.f / s.e - A @ c) / s.scale


def joint(ws, free_u=False, orbit=None):
    """Fit light curves with one (a, b), one t0 per visit, one rp each. orbit=(a, b) holds it. Errors from the scaled covariance."""
    vis = list(dict.fromkeys(w.d["v"] for w in ws))
    o = ws[0].d["orbit"]
    x0 = ([] if orbit else [o["a"], max(o["a"] * np.cos(np.radians(o["inc"])), 0.02)])
    na = len(x0)
    ref = [next(w.d["orbit"]["t0"] for w in ws if w.d["v"] == v) for v in vis]
    x0 += [1.0] * len(vis) + [np.sqrt(np.median(w.d["prod"]) / 1e6) for w in ws]
    lo, hi = [1.0, 0.0][:na] + [0.95] * len(vis) + [0.01] * len(ws), [100.0, 0.99][:na] + [1.05] * len(vis) + [0.4] * len(ws)
    if free_u:
        x0 += [float(np.clip(z, 0.02, 0.98)) for w in ws for z in w.u]
        lo += [0.0] * 2 * len(ws)
        hi += [1.0] * 2 * len(ws)
    nu = na + len(vis) + len(ws)

    def f(x):
        a, b = orbit if orbit else x[:2]
        return np.concatenate([w.res(a, b, ref[vis.index(w.d["v"])] + x[na + vis.index(w.d["v"])] - 1.0, x[na + len(vis) + i],
                                     x[nu + 2 * i:nu + 2 * i + 2] if free_u else None) for i, w in enumerate(ws)])

    s = least_squares(f, x0, bounds=(lo, hi), x_scale="jac", diff_step=1e-6 if not free_u else 1e-5, xtol=1e-12, ftol=1e-13, gtol=1e-12, max_nfev=300)
    cov = np.linalg.pinv(s.jac.T @ s.jac)
    e = np.sqrt(np.abs(np.diag(cov)))
    a, b = orbit if orbit else s.x[:2]
    rp = s.x[na + len(vis):nu]
    return dict(a=a, b=b, inc=float(np.degrees(np.arccos(b / a))), ea=e[0] if na else 0.0, eb=e[1] if na else 0.0, cov=cov[:2, :2] if na else None,
                t0={v: ref[i] + s.x[na + i] - 1.0 for i, v in enumerate(vis)}, et0={v: e[na + i] * 86400 for i, v in enumerate(vis)}, rp=rp,
                edepth=2 * rp * e[na + len(vis):nu] * 1e6, chi2=2 * s.cost, res=s.fun, u=s.x[nu:].reshape(-1, 2) if free_u else None)


def beta(w, r):
    """Median ratio of binned scatter to white noise over 2 to 30 minutes."""
    dt = np.median(np.diff(w.t)) * 1440
    o = []
    for m in BETA_MIN:
        n = int(round(m / dt))
        k = len(r) // n if n > 1 else 0
        if k > 8:
            o.append(r[:k * n].reshape(k, n).mean(1).std() * np.sqrt(n) / r.std())
    return max(1.0, float(np.median(o))) if o else 1.0


def orb(d, j):
    return dict(t0=j["t0"][d["v"]], per=d["per"], a=j["a"], inc=j["inc"])


def alt_ld(d):
    """Another stellar grid's coefficients minus the MPS-ATLAS set 1 ones, added to production: bins, white, grid name."""
    v, det, n = d["v"], d["det"], len(d["ld"])
    if det.startswith("order"):
        z = np.load(f"{ROB}soss/ldalt_{v}_{det}.npz")
        df = z["stagger"] - z["mps1"]
        w = np.nanmedian(d["flux"], 1)
        return d["ld"] + df, d["wld"] + (w[:, None] * df).sum(0) / w.sum(), "stagger"
    if det == "nrcalong":
        z = np.load(f"{ROB}nircam/ld_{v}.npz")
        df = z["stagger"] - z["mps1_tri"]
    else:
        c = pd.read_csv(f"{LDG}coeffs_{planet}.csv") if glob.glob(f"{LDG}coeffs_{planet}.csv") else None
        if c is None:
            return None
        c = c[(c["mode"] == ("G395M" if n == 58 else "G395H")) & (c.segment == (1 if det == "nrs2" else 0))]
        g = {k: pd.concat([x[x.bin >= 0].sort_values("bin"), x[x.bin == -1]])[["u1", "u2"]].to_numpy() for k, x in c.groupby("variant")}
        df = g["stagger"] - g["mps1_tri"]
    assert len(df) == n + 1, (v, det, len(df), n)
    return d["ld"] + df[:-1], d["wld"] + df[-1], "stagger"


D = [load(v, det) for v, dets in VISITS[planet] for det in dets.split()]
for d in D:  # position terms: relative to the kept integrations, in units of their scatter, outliers over 5 sigma held at the median
    d["regs_std"] = []
    for r in d["regs"]:
        m = np.median(r[d["wgood"]])
        s = 1.4826 * np.median(np.abs(r[d["wgood"]] - m))
        z = (r - m) / s
        z[np.logical_not(np.abs(z) < 5)] = 0.0  # also nan
        d["regs_std"].append(z * 1e-4)  # about the size of a flux term
R = {}
W = []
for d in D:
    w = White(d)
    own = joint([w])
    w.scale = np.sqrt(own["chi2"] / (len(w.t) - 4 - len(w.B)))
    own = joint([w])
    w.beta = beta(w, own["res"])
    w.own = own
    d["ownj"] = own
    W.append(w)
    p = d["oj"]
    print(f"{d['v']:17s} {d['det']:8s} own lsq a {own['a']:.4f}+-{own['ea']:.4f} b {own['b']:.4f}+-{own['eb']:.4f} | production a {p['a_rs']:.4f} "
          f"b {p['a_rs'] * np.cos(np.radians(p['inc'])):.4f} | t0 lsq-prod {(own['t0'][d['v']] - d['orbit']['t0']) * 86400:+.1f} s +-{own['et0'][d['v']]:.1f} | "
          f"scale {w.scale:.2f} (prod {p['scatter_mult']:.2f}) beta {w.beta:.2f}", flush=True)


def consist(ws, tag, **kw):
    """Compare one shared (a, b) with separate ones: rise of chi2, plain and with each curve's errors widened by its beta."""
    sep = [joint([w], **kw) for w in ws]
    j = joint(ws, **kw)
    for w in ws:
        w.scale *= w.beta
    sb, jb = [joint([w], **kw) for w in ws], joint(ws, **kw)
    for w in ws:
        w.scale /= w.beta
    nv = len({w.d["v"] for w in ws})
    dof = 2 * (len(ws) - 1) + (len(ws) - nv)
    print(f"  {tag}: a {j['a']:.4f}+-{j['ea']:.4f} b {j['b']:.4f}+-{j['eb']:.4f} inc {j['inc']:.4f} | chi2 rise {j['chi2'] - sum(x['chi2'] for x in sep):.1f} "
          f"(with beta {jb['chi2'] - sum(x['chi2'] for x in sb):.1f}) for {dof}", flush=True)
    return j, dict(planet=planet, tag=tag, a=j["a"], ea=j["ea"], b=j["b"], eb=j["eb"], rise=j["chi2"] - sum(x["chi2"] for x in sep),
                   rise_beta=jb["chi2"] - sum(x["chi2"] for x in sb), dof=dof)


rows = []
J = {}
for v in dict.fromkeys(d["v"] for d in D):
    ws = [w for w in W if w.d["v"] == v]
    if len(ws) > 1:
        J[v], r = consist(ws, v)
        rows.append(r)
        rows.append(consist(ws, v + " free LD", free_u=True)[1])
    else:
        J[v] = ws[0].own
if len(VISITS[planet]) > 1:
    J["all"], r = consist(W, "all visits")
    rows.append(r)
    rows.append(consist(W, "all visits free LD", free_u=True)[1])
    per = D[0]["per"]
    ts = np.array([J["all"]["t0"][v] for v, _ in VISITS[planet]])
    et = np.array([J["all"]["et0"][v] for v, _ in VISITS[planet]])
    ep = np.round((ts - ts[0]) / per)
    A = np.stack([np.ones(len(ts)), ep], 1) / et[:, None]
    print("  transit times against the held period, s:", ((ts - ts[0] - ep * per) * 86400).round(1), "+-", et.round(1), "epochs", ep, flush=True)
    if len(ts) > 2:
        c = np.linalg.lstsq(A, (ts - ts[0] - ep * per) * 86400 / et, rcond=None)[0]
        print("    after a line:", ((ts - ts[0] - ep * per) * 86400 - c[0] - c[1] * ep).round(1), flush=True)
else:
    J["all"] = J[VISITS[planet][0][0]]
for d, w in zip(D, W):  # part of the depth error that comes from the orbit (common to every bin of the detector)
    for tag, j in (("own", w.own), ("visit", J[d["v"]]), ("all", J["all"])):
        base = joint([w], orbit=(j["a"], j["b"]))["rp"][0] ** 2 * 1e6
        L = np.linalg.cholesky(j["cov"] + 1e-18 * np.eye(2))
        g = [(joint([w], orbit=(j["a"] + L[0, k], max(j["b"] + L[1, k], 0.0)))["rp"][0] ** 2 * 1e6 - base) for k in range(2)]
        d["orbit_err_" + tag] = float(np.hypot(*g))
        d["white_" + tag] = base
for d, w in zip(D, W):
    b0 = bins(d, d["orbit"])
    R0 = dict(wl_lo=d["lo"], wl_hi=d["hi"], prod=d["prod"], perr=d["perr"], base=b0[0], berr=b0[1], bchi=b0[2], n=b0[3])
    for tag, j in (("visit", J[d["v"]]), ("all", J["all"]), ("ownlsq", w.own)):
        R0[tag] = bins(d, orb(d, j))[0]
    if d["regs"]:
        p1 = bins(d, d["orbit"], position=True)
        wp = White(d, position=True)
        wp.scale = w.scale
        op = joint([wp])
        d["pos_orbit"] = (op["a"], op["b"], op["chi2"] - w.own["chi2"], len(w.t))
        # orbit refitted with the terms, moved by the same amount from production
        pr = d["orbit"]
        bp = pr["a"] * np.cos(np.radians(pr["inc"])) + op["b"] - w.own["b"]
        ap = pr["a"] + op["a"] - w.own["a"]
        p2 = bins(d, dict(t0=pr["t0"] + op["t0"][d["v"]] - w.own["t0"][d["v"]], per=d["per"], a=ap, inc=float(np.degrees(np.arccos(abs(bp) / ap)))), position=True)
        R0.update(pos=p1[0], pos_err=p1[1], pos_chi=p1[2], pos2=p2[0])
    for k in ("orbit_err_own", "orbit_err_visit", "orbit_err_all", "white_own", "white_visit", "white_all"):
        R0[k] = d[k]
    if d["regs"]:
        R0["pos_orbit"] = np.array(d["pos_orbit"])
    R0["scale"], R0["beta"] = w.scale, w.beta
    R[d["v"], d["det"]] = R0
    x = b0[0] - d["prod"]
    print(f"{d['v']:17s} {d['det']:8s} control minus production: mean {np.nanmean(x):+.1f} rms {np.nanstd(x):.1f} max {np.nanmax(np.abs(x)):.1f} ppm", flush=True)

# limb-darkening transfer: the star follows another grid, we fit ours; noiseless curves at the shared orbit and production depths
T = [alt_ld(d) for d in D]
if all(t is not None for t in T):
    Wa, S = [], []
    for d, t in zip(D, T):
        o = orb(d, J["all"])
        q = batman.TransitParams()
        q.t0, q.per, q.a, q.inc, q.ecc, q.w, q.limb_dark = o["t0"], o["per"], o["a"], o["inc"], 0.0, 90.0, "quadratic"
        q.rp, q.u = np.sqrt(np.median(d["prod"]) / 1e6), list(t[1])
        m = batman.TransitModel(q, d["time"])
        wf = m.light_curve(q)
        fl = []
        for k in range(len(d["flux"])):
            q.rp, q.u = np.sqrt(d["prod"][k] / 1e6), list(t[0][k])
            fl.append(m.light_curve(q))
        dd = dict(d, steps=[], r1=None, wr1=None)
        S.append((dd, np.array(fl)))
        wa = White(dd, flux=wf)
        wa.e, wa.f = np.full(len(wa.t), np.median(d["werr"][d["wgood"]]) / np.median(d["wflux"][d["wgood"]])), wa.f
        Wa.append(wa)
    ja = joint(Wa)
    for (dd, fl), wa, d in zip(S, Wa, D):
        jo, jv = joint([wa]), joint([x for x in Wa if x.d["v"] == d["v"]])
        for tag, j in (("own", jo), ("visit", jv), ("all", ja)):
            R[d["v"], d["det"]]["ldt_" + tag] = bins(dd, orb(dd, j), flux=fl)[0] - d["prod"]
        print(f"  Stagger star: {d['v']} {d['det']} own a {jo['a']:.4f} b {jo['b']:.4f}; shared a {ja['a']:.4f} b {ja['b']:.4f}", flush=True)
else:
    print("  no other grid's coefficients for the limb-darkening transfer")
np.savez(f"{out}/{planet}.npz", **{f"{v}|{d}|{k}": x for (v, d), r in R.items() for k, x in r.items()})
pd.DataFrame(rows).to_csv(f"{out}/{planet}_consistency.csv", index=False)
print("DONE", planet)
