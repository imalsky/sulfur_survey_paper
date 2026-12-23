"""Likelihood of a MIRI run's rows over the Mie cloud's two parameters for several minerals; everything else of a row is kept.

    python grid.py NAME N_ROWS [MIRI.csv]      writes NAME.npz (NAME_other.npz with another MIRI table in place of the run's): lnl and chi2 [row, mineral, log10 X, log10 r], best depth per mineral

The gases' transmission along each chord is computed once per row and the cloud's is added to it, as the engine does, so a row
costs little more than one spectrum. ln L is integrated over lnR0 and the offsets (spots.py).
"""
import json
import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
S = HERE.parent
sys.path[:0] = [str(S), str(S / "exact")]
import exact_spectra as X  # noqa: E402
from retrieval_framework import config_schema as C  # noqa: E402

LX = np.concatenate([[-11.0, -9.0, -8.0], np.arange(-7.0, -1.19, 0.2)])
LR = np.arange(-3.0, 1.01, 0.4)
MINERALS = ("MgSiO3_amorph_sol-gel", "Mg2SiO4_amorph_sol-gel")
name, n = sys.argv[1], int(sys.argv[2])
run = S / "runs" / name
d = json.loads((run / "config.nas.json").read_text())
X.HERE = HERE
kw = {"infer_lnM": False, "c_o_prior_shape": "linear"} | d
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in kw.items() if k in {f.name for f in fields(C.Config)}}
kw.update(vulcan_cfg_name=str(run / "vulcan_cfg.yaml"), out_dir=HERE / "out", obs_dir=X.write_bins(name, d))
tag, extra = name, sys.argv[3] if len(sys.argv) > 3 else None
if extra:
    (kw["obs_dir"] / d["obs_products"]["MIRI"][0]).write_text(Path(extra).read_text())
    kw["obs_wl_hi"], tag = 12.1, f"{name}_other"
cfg = C.Config(**kw)
C.export_network(cfg)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
import spots  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402
from vulcan_forward import _rt_opacity as RO, aerosol, constants  # noqa: E402

plain, held = RO._ckd_continuum, []


def continuum(art, *a, **k):
    """The engine's continuum without its own aerosol, plus the held extinction per gram of atmosphere."""
    if not held:
        return plain(art, *a, **k)
    a = list(a)
    a[-1] = None
    return plain(art, *a, **k) + held[-1][None, :] * (jnp.asarray(art.dParr)[:, None] * constants.BAR_CGS / a[7])


RO._ckd_continuum = continuum
pipe = P.build_pipeline(cfg)
edges = pipe.fwd.rt.nu_edges
kappa = []
for m in MINERALS:
    t = aerosol.load_table(m, cfg.mie_ln_sigma, edges)
    kappa.append([[np.interp(q, t.log10_r_um, c) for c in t.log_kappa.T] for q in LR])
kappa = jnp.asarray(np.exp(np.array(kappa)))  # [mineral, r, band]
obs = pipe.obs
o = {k: np.asarray(obs[k]) for k in ("wl", "depth", "sigma", "group")} if extra else np.load(run / "observations.npz")
if not np.allclose(np.asarray(obs["wl"]), o["wl"], rtol=0, atol=1e-9):
    raise RuntimeError("bins are not the run's")


def one(y, th, k):
    def at(x):
        held.append(10.0**x * k)
        try:
            return pipe._mu_from_column((y, th))
        finally:
            held.pop()

    return jax.vmap(at)(jnp.asarray(LX))


row = pipe.fwd.rt.jit(lambda y, th, ks: jax.vmap(lambda k: one(y, th, k))(ks))
r = np.load(run / "rows.npz")
p = np.cumsum(r["iw"]) / r["iw"].sum()
rows, count = np.unique(np.searchsorted(p, (np.arange(n) + 0.5) / n), return_counts=True)
order = np.random.default_rng(0).permutation(len(rows))  # so that a part of the run is a fair sample
rows, count = rows[order], count[order]
th = np.array(jax.vmap(pipe.theta_from_u)(jnp.asarray(r["u"][rows])))
names = list(pipe.names)
i0, ix, ir = (names.index(k) for k in ("lnR0", "log10X_mie", "log10r_mie"))


class L(spots.Run):
    def __init__(self):
        self.d, self.sig, self.g = o["depth"], o["sigma"], o["group"].astype(str)
        self.groups, self.ref = list(dict.fromkeys(self.g)), d["offset_reference"]

    def lnl(self, mu, h):
        self.mu, self.h = mu, np.broadcast_to(h, mu.shape)
        x0 = np.zeros(mu.shape[:-1])
        t = [self.group_terms(g, np.ones((self.g == g).sum()), x0) for g in self.groups]
        rr, rt, tt = (sum(q[k] for q in t) for k in range(3))
        return self.log_l(t), rr - rt**2 / tt


lik, t0, res = L(), time.time(), {k: [] for k in ("lnl", "chi2", "best", "own", "dmu", "own_lnl", "own_chi2", "check")}
flat = kappa.reshape(-1, kappa.shape[-1])
for i, j in enumerate(rows):
    y, t = jnp.asarray(r["Y"][j], jnp.float64), th[i]
    up = t.copy()
    up[i0] += X.DLNR0
    a, b = np.asarray(pipe.observed_depth_from_y_jit(jnp.stack([y, y]), jnp.asarray(np.stack([t, up]))), float)
    mu = np.asarray(row(y, jnp.asarray(t), flat), float).reshape(len(MINERALS), len(LR), len(LX), -1).swapaxes(1, 2)
    h = (b - a) / X.DLNR0 - 2 * a
    lnl, chi = lik.lnl(mu, h)
    ol, oc = lik.lnl(a[None], h)
    k = lnl.reshape(len(MINERALS), -1).argmax(1)
    m = MINERALS.index(d["mie_species"])  # the row's own spectrum against the grid's nearest radius, X interpolated
    q = int(np.abs(LR - t[ir]).argmin())
    near = np.array([np.interp(t[ix], LX, c) for c in mu[m, :, q].T])
    for key, v in {"lnl": lnl, "chi2": chi, "best": mu.reshape(len(MINERALS), -1, mu.shape[-1])[np.arange(len(MINERALS)), k], "own": a, "dmu": (b - a) / X.DLNR0, "own_lnl": ol[0], "own_chi2": oc[0], "check": [np.abs(near - a).max() * 1e6, LR[q] - t[ir]]}.items():
        res[key].append(v)
    if i % 50 == 1 or i == len(rows) - 1:
        print(name, i, len(rows), f"{time.time() - t0:.0f} s; grid against the row's own spectrum {res['check'][-1][0]:.1f} ppm at {res['check'][-1][1]:+.2f} dex", flush=True)
        np.savez(HERE / f"{tag}.npz", wl=o["wl"], sigma=o["sigma"], row=rows[: i + 1], count=count[: i + 1], theta=th[: i + 1], names=np.array(names), lx=LX, lr=LR, minerals=np.array(MINERALS), own_mineral=d["mie_species"], **{k: np.array(v) for k, v in res.items()})
print(name, "done", flush=True)
