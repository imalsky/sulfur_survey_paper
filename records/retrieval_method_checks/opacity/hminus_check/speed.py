"""Time the transmission RT with and without the H- term, and print its depth change, on a WASP-17b-like column."""

import time

import numpy as np
from vulcan_forward import vulcan_chem  # noqa: F401  # import order: vulcan_chem before exojax
import jax
import jax.numpy as jnp
from vulcan_forward.exojax_rt import build_rt_model

MOLS = ["H2O", "CO2", "CO", "CH4", "NH3", "SO2", "H2S"]
rt = build_rt_model(
    {
        "molecules": MOLS,
        "nu_min": 1e4 / 5.25,
        "nu_max": 1e4 / 1.02,
        "art_nlayer": 100,
        "art_ptop_bar": 1e-8,
        "art_pbtm_bar": 10.0,
        "rp_cm": 1.36e10,
        "gs_cgs": 369.0,
        "rstar_cm": 1.49 * 6.957e10,
        "p_ref_bar": 1.0,
    }
)
n = len(rt.p_art_bar)
vmr = {"H2O": 1e-3, "CO2": 1e-6, "CO": 1e-3, "CH4": 1e-8, "NH3": 1e-8, "SO2": 1e-7, "H2S": 1e-5}
ins = dict(
    vmr={k: jnp.full(n, v) for k, v in vmr.items()},
    vmr_h2=jnp.full(n, 0.84),
    vmr_he=jnp.full(n, 0.16),
    T_art=jnp.full(n, 1700.0),
    mmw_art=jnp.full(n, 2.35),
)
f0 = jax.jit(lambda: rt.transmission_depth(**ins))
f1 = jax.jit(lambda h: rt.transmission_depth(hminus=h, **ins))
base = np.asarray(f0())
np.asarray(f1(-10.19))
for name, f, a in (("no H-", f0, ()), ("H-", f1, (-10.19,))):
    t = time.perf_counter()
    for _ in range(20):
        np.asarray(f(*a))
    print(f"{name}: {(time.perf_counter() - t) / 20 * 1e3:.2f} ms per spectrum ({base.size} bands)")
wl = 1e4 / (0.5 * (rt.nu_edges[1:] + rt.nu_edges[:-1]))
for x in (-12.0, -11.0, -10.19, -9.0):
    d = (np.asarray(f1(x)) - base) * 1e6
    sel = lambda a, b: d[(wl >= a) & (wl < b)].mean()
    print(
        f"log10 X_H- {x:6.2f}: mean depth change 1.02-1.2 um {sel(1.02, 1.2):7.1f} ppm, 1.2-1.4 {sel(1.2, 1.4):7.1f}, "
        f"1.4-1.64 {sel(1.4, 1.64):7.1f}, beyond 1.65 max |{np.abs(d[wl > 1.65]).max():.2e}|"
    )
