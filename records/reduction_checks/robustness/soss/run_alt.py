"""One visit, every alternative, every order: least-squares refits on the Stage 4 sci light curves.
usage: run_alt.py TARGET   -> alt_<target>.pkl {order: {alt_name: dict(depth, err, s, n, u)}} (base = production refit)
Alternatives (one at a time against production): see ALT NAMES in the code; per-visit event handling from targets.toml.
"""
import pickle
import sys
import time

import numpy as np

import orb
import rb

tgt = sys.argv[1]
orders = ["order1"] if tgt.startswith("WASP-166") else ["order1", "order2"]
VS = {o: rb.load(tgt, o) for o in orders}
name = tgt.replace("_SOSS", "")
LIT_A, LIT_INC = orb.literature(name)
AU_RS = 215.03215567
SEC = 1 / 86400.0


def inc_from_b(a, b):
    return float(np.degrees(np.arccos(b / a)))


def paper_orbit(v, o):
    """Orbit of the visit's paper where its numbers are on disk (HAT-P-12b Heinke, WASP-166b Mayo, WASP-107b Krishnamurthy)."""
    p = dict(v["orbit"])
    if name == "HAT-P-12b":
        p.update(t0=60115.447938, a=11.69, inc=inc_from_b(11.69, 0.258), per=3.21305751)
    elif name == "WASP-166b":
        p.update(t0=60309.390933, a=11.07, inc=87.78)
    elif name == "WASP-107b":
        a = 0.0566 * AU_RS / 0.67
        b = {"order1": 0.1191, "order2": 0.1395}[o]
        t0 = {"order1": 2460107.50587072, "order2": 2460107.50585112}[o] - 2400000.5
        p.update(t0=t0, a=a, inc=inc_from_b(a, b))
    else:
        return None
    return p


def trim_variants(v):
    """Removed-integration sets for the start trim: none (restore), +30 min, +60 min from the first integration."""
    out = {}
    n_trim = max([b for a, b in v["clip"] if a == 0], default=0)
    r = v["removed"].copy()
    r[:n_trim] = False
    out["trim_none"] = r
    for mins in (30, 60):
        r2 = v["removed"].copy()
        r2 |= (v["time"] - v["time"][0]) < mins / 1440.0
        out[f"trim_p{mins}m"] = r2
    return out


def event_variants(v, o):
    """(name, kwargs) of the visit's tilt, spot, dip alternatives (stricter and looser)."""
    out = []
    t = v["time"]
    if name == "HAT-P-12b":
        r = v["removed"].copy()
        r[165:181] = False
        out.append(("event_spot_kept", dict(remove=r)))
        r = v["removed"].copy()
        r[160:186] = True
        out.append(("event_spot_wide", dict(remove=r)))
    if name == "WASP-107b":
        r = v["removed"].copy()
        r |= np.abs(t - 60106.95943) < 10 / 1440.0
        out.append(("event_dip_masked", dict(remove=r)))
    if name == "TOI-1130b":
        e = v["events"][0]
        r = v["removed"].copy()
        r[e] = False
        out.append(("event_none", dict(remove=r, steps=[])))  # no step, integration 217 kept
        r = v["removed"].copy()
        out.append(("event_clip_nostep", dict(remove=r, steps=[])))  # integration 217 out, no step
        r = v["removed"].copy()
        out.append(("event_step240", dict(remove=r, steps=[float(t[240])])))
        r = v["removed"].copy()
        r[:e] = True
        out.append(("event_trim_before_kink", dict(remove=r, steps=[])))  # Barat et al.: trim the integrations before it
    if name == "WASP-96b":
        # scan the white light for a step near integration 200
        tw, fw, ew, g = orb._white_data(v)
        idx = np.flatnonzero(g)
        import batman

        qq = batman.TransitParams()
        o_ = v["orbit"]
        qq.t0, qq.per, qq.a, qq.inc, qq.ecc, qq.w = o_["t0"], o_["per"], o_["a"], o_["inc"], 0.0, 90.0
        qq.rp, qq.limb_dark, qq.u = v["orbit_json"]["rp"], "quadratic", list(v["ldw"][0])
        mod = batman.TransitModel(qq, tw).light_curve(qq)
        # linear baseline + transit, fitted by scaling: residual of a (c0 + c1 dt) * transit fit
        A = np.vstack([mod, mod * (tw - tw.mean())]).T
        coef = np.linalg.lstsq(A / ew[:, None], fw / ew, rcond=None)[0]
        res = fw - A @ coef
        best = (0, None)
        for k in range(150, 251):
            s = (idx >= k).astype(float) * mod
            A2 = np.vstack([A.T, s]).T
            c2 = np.linalg.lstsq(A2 / ew[:, None], fw / ew, rcond=None)[0]
            chi = np.sum(((fw - A2 @ c2) / ew) ** 2)
            d = np.sum(((fw - A @ coef) / ew) ** 2) - chi
            if d > best[0]:
                best = (d, k, c2[-1])
        k = best[1]
        print(f"WASP-96b white-light step scan near 200: best integration {k}, dchi2 {best[0]:.1f}, step {best[2]:.2e}")
        out.append(("event_step_best", dict(steps=[float(t[k])])))
        r = v["removed"].copy()
        r[k - 1 : k + 2] = True
        out.append(("event_step_best_clip3", dict(remove=r, steps=[float(t[k])])))
        out.append(("event_step200", dict(steps=[float(t[200])])))
    return out


def run(v, o, other=None):
    n = len(v["flux"])
    res = {}
    orbits = {}

    def go(label, **kw):
        t0 = time.time()
        res[label] = rb.arrays(rb.fit_all(v, **kw), n)
        print(f"{tgt} {o} {label}: {time.time() - t0:.0f}s", flush=True)

    go("base")
    orbits["base"] = dict(v["orbit"])
    # (1) limb darkening: other stellar-model grids (differential), prior-widened, free
    la = np.load(f"{rb.OUT}/ldalt_{tgt}_{o}.npz")
    for var in ("stagger", "kurucz", "mps2"):
        go(f"ld_{var}", ld_arr=v["ld"] + (la[var] - la["mps1"]))
    go("ld_prior0.1", ld="prior", ld_sigma=0.1)
    go("ld_prior0.2", ld="prior", ld_sigma=0.2)
    go("ld_free", ld="free")
    # (2) orbit
    w = orb.white_fit([v], free=("t0",), fixed=dict(a=LIT_A, inc=LIT_INC))
    orbits["orbit_lit"] = {k: w[k] for k in ("t0", "per", "a", "inc")}
    go("orbit_lit", orbit=orbits["orbit_lit"])
    po = paper_orbit(v, o)
    if po is not None:
        orbits["orbit_paper"] = po
        go("orbit_paper", orbit=po)
    if other is not None:
        j = orb.white_fit([v, other] if o == "order1" else [other, v])
        orbits["orbit_joint"] = {k: j[k] for k in ("t0", "per", "a", "inc")}
        go("orbit_joint", orbit=orbits["orbit_joint"])
    pb = orb.posterior_b_orbits(v)
    orbits["orbit_bm"], orbits["orbit_bp"] = pb["bm"], pb["bp"]
    go("orbit_bm", orbit=pb["bm"])
    go("orbit_bp", orbit=pb["bp"])
    # (3) baseline
    go("base_const", baseline="const")
    go("base_quad", baseline="quad")
    # (4) start trim
    for lab, r in trim_variants(v).items():
        first = v["time"][np.flatnonzero(np.logical_not(r))[0]]
        # a step time before every kept integration is degenerate with c0: the term is dropped in that variant
        go(lab, remove=r, steps=[ts for ts in v["steps_t"] if ts > first])
    # (5) rejection and events
    go("clip3", clip_sigma=3.0)
    go("clip4", clip_sigma=4.0)
    go("clip5", clip_sigma=5.0)
    for lab, kw in event_variants(v, o):
        go(lab, **kw)
    res["_meta"] = dict(n_masked_s4=int(v["mask"].sum()), orbit=v["orbit"], lit=(LIT_A, LIT_INC),
                        n_int=int(v["time"].size), removed=int(v["removed"].sum()), orbits=orbits)
    return res


out = {}
for o in orders:
    other = VS["order2"] if (o == "order1" and "order2" in VS) else (VS["order1"] if o == "order2" else None)
    out[o] = run(VS[o], o, other)
    pickle.dump(out, open(f"{rb.OUT}/alt_{tgt}.pkl", "wb"))
open(f"{rb.OUT}/alt_{tgt}.done", "w").write("done\n")
