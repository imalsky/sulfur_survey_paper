"""Column excess of every visit: variance of the high-passed column depths less the light curves' own noise."""
import os, numpy as np, cl
from colscale import hp
from types import SimpleNamespace
hd = {}
for g, p in [("F322W2", p) for p in ("HD189733b", "HD209458b", "WASP-80b", "WASP-107b", "GJ3470b", "WASP-39b")] + [("F444W", "HD189733b"), ("F444W", "HD209458b"), ("F444W", "WASP-80b"), ("F444W", "WASP-107b")]:
    f = cl.X + ("col_" if g == "F322W2" else "col444_") + p + ".npz"
    z = np.load(f); epf, _ = cl.lib.settings(f"{p}_{g}"); d = SimpleNamespace(**{k: z[k] for k in z}); d.epf = epf; d.t = d.t_int.mean(1); d.r1 = float(epf["r1"]) if "r1" in epf else None; d.mid = 0.5 * (d.lo + d.hi)
    u = (d.wave > d.lo[0]) & (d.wave < (3.98 if g == "F322W2" else 4.95)) & (np.abs(d.F).sum(1) > 0) & np.isfinite(d.F).all(1); ref = float(epf["rp"]) ** 2; n = d.F[u] / d.F[u].mean(1)[:, None]
    P, f0 = cl.filt(d, [np.interp(np.median(d.wave[u]), d.mid, d.ld[:, q]) for q in (0, 1)], ref)
    X = np.stack([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-(d.r1 or 5) * (d.t - d.t0start)), 1 - f0], 1); H = np.eye(len(d.t)) - X @ np.linalg.pinv(X); r = n @ H
    e = hp(n @ P, 20); s2 = (r * r).sum(1) / (len(d.t) - 4) * (P @ P) * 0.945; k = np.abs(e) < 6 * np.sqrt(np.median(e**2)) * 1.2
    v = e[k].var() / 0.945 - s2[k].mean() / 0.945; er = np.sqrt(2 / k.sum()) * e[k].var() / 0.945; nb = np.array([((d.wave >= a) & (d.wave < b)).sum() for a, b in zip(d.lo, d.hi)]); med = ref
    print(f"{g} {p:10s} cols {k.sum()} peak {d.medflux.max():6.0f} e-, column excess {v*1e12:6.0f} +- {er*1e12:5.0f} ppm2 = {np.sign(v)*abs(v)**.5/med*100:+.2f} % of the depth ({np.sqrt(max(v-er,0))/med*100:.2f}-{np.sqrt(max(v+er,0))/med*100:.2f}); in an R 100 bin of {np.median(nb):.0f} columns {np.sqrt(max(v,0)/np.median(nb))*1e6:4.1f} ppm [{np.sqrt(max(v-er,0)/np.median(nb))*1e6:.1f}-{np.sqrt(max(v+er,0)/np.median(nb))*1e6:.1f}]")
    if g == "F322W2": hd[p] = (e, max(v, 0) ** .5)
a = "HD189733b"
for a in ("HD189733b", "HD209458b"):
    for b in hd:
        if b != a and hd[b][1] > 0: c = np.mean(hd[a][0] * hd[b][0]); s = hd[a][1] * hd[b][1]; print(f"shared fraction of the column excess, {a} and {b}: {c/s:+.2f} +- {np.sqrt(hd[a][0].var()*hd[b][0].var()/len(hd[a][0]))/s:.2f}")
