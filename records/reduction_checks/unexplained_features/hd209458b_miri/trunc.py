"""How far a partial transit moves a MIRI depth: the four full transits cut like HD 209458b's visit (data end 0.87 h, and 0.284 of the transit, after first contact), depth against the full one by band; and HD 209458b with other baselines."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import numpy as np, lib
from scipy.optimize import least_squares
from multiprocessing import Pool
BANDS = ((5, 6), (6, 7.5), (7.5, 9), (9, 10), (5, 10)); CUT0 = dict(zip(lib.VISITS, (6, 10000, 0, 9, 0)))
def series(L, lo, hi, bs=60.):
    """Band light curve in 60 s means: channels weighted equally in photons, each normalised."""
    k = [i for i, w in enumerate(L["wave"]) if lo <= w < hi]; d = L["d"]; t = L["t"]; f = d.data.values[k].astype(float); e = d.err.values[k].astype(float); m = d.mask.values[k].astype(bool); f[m] = np.nan; med = np.nanmedian(f, 1, keepdims=True); w = (med / np.nanmedian(e, 1, keepdims=True))**2; x = f / med; ok = np.isfinite(x); y = np.nansum(np.where(ok, x, 0) * w, 0) / np.sum(ok * w, 0); keep = np.isfinite(y); idx = np.arange(len(t))
    for a, b in L["clip"]: keep &= ~((idx >= a) & (idx < b)) if a != 0 else True
    ld = (np.array([L["ld"][i] for i in k]) * w).sum(0) / w.sum(); return t[keep], y[keep], ld, idx[keep]
def fit(t, y, L, ld, start, end, shape):
    """shape: lin, quad, exp (one free exponential, rate 5-100 per day) x batman; returns depth ppm, error."""
    o = L["orb"]; k = (t >= start) & (t <= end); n = max(1, int(round(60 / (np.median(np.diff(t)) * 86400)))); T, Y = t[k], y[k]; N = len(T) // n; T, Y = T[:N * n].reshape(N, n).mean(1), np.median(Y[:N * n].reshape(N, n), 1); p = lib.batman.TransitParams(); p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = o["t0"], o["per"], .12, o["a"], o["inc"], o["ecc"], o["w"]; p.limb_dark, p.u = "quadratic", list(ld); bm = lib.batman.TransitModel(p, T, supersample_factor=3, exp_time=n * np.median(np.diff(t))); u = T - T[0]; s = np.std(np.diff(Y)) / 2**.5
    def mod(x, r=None):
        p.rp = x[0]; b = 1 + x[2] * (u - u.mean()); b = b + (x[3] * (u - u.mean())**2 if shape == "quad" else 0) + (x[3] * np.exp(-r * u) if r else 0); return bm.light_curve(p) * b * x[1]
    best = None
    for r in ([None] if shape != "exp" else np.geomspace(5, 100, 9)):
        q = least_squares(lambda x: (Y - mod(x, r)) / s, [.13, 1, 0] + ([0.] if shape != "lin" else []), x_scale=[.01, .001, .01] + ([.01] if shape != "lin" else []))
        if best is None or q.cost < best.cost: best = q
    c = np.linalg.inv(best.jac.T @ best.jac); return best.x[0]**2 * 1e6, 2e6 * best.x[0] * c[0, 0]**.5
def one(v):
    L = lib.load(v); o = L["orb"]; out = []; per = np.round((np.median(L["t"]) - o["t0"]) / o["per"]); o["t0"] += per * o["per"]; k = np.sqrt((1 + .13)**2 - (o["a"] * np.cos(np.radians(o["inc"])))**2); T14 = o["per"] / np.pi * np.arcsin(k / o["a"] / np.sin(np.radians(o["inc"]))); c1 = o["t0"] - T14 / 2; out.append(f"\n{v}: T14 {T14 * 24:.2f} h, {24 * (c1 - L['t'][0]):.1f} h before first contact, data end {24 * (L['t'][-1] - c1):.2f} h after it")
    for lo, hi in BANDS:
        t, y, ld, ix = series(L, lo, hi)
        if v == "HD209458b":
            r = [(s, pre, *fit(t, y, L, ld, max(c1 - pre / 24, t[0]), t[-1], s)) for s, pre in (("lin", 3.2), ("lin", 1), ("lin", 2), ("lin", 6.3), ("quad", 3.2), ("quad", 6.3), ("exp", 6.3))]; out.append(f"  {lo}-{hi} um: " + "; ".join(f"{s} {pre} h {d:.0f}+-{e:.0f}" for s, pre, d, e in r)); continue
        s0 = t[0] + (CUT0[v] and (L["t"][CUT0[v]] - L["t"][0])); full = {s: fit(t, y, L, ld, s0, t[-1], s) for s in ("lin", "exp")}; line = f"  {lo}-{hi} um: full lin {full['lin'][0]:.0f}, exp {full['exp'][0]:.0f}; cut less full(exp):"
        for h, tag in ((.87 / 24, "0.87 h"), (.284 * T14, "0.284 T14")):
            for s, pre in (("lin", 3.2), ("exp", 9)): d, e = fit(t, y, L, ld, max(s0, c1 - pre / 24), c1 + h, s); line += f" | {tag} {s} {d - full['exp'][0]:+.0f}+-{e:.0f}"
        out.append(line)
    return "\n".join(out)
if __name__ == "__main__":
    with Pool(4) as p:
        for r in p.imap(one, ["HD209458b", "WASP-107b", "WASP-80b", "WASP-39b", "HAT-P-12b"]): print(r, flush=True)
