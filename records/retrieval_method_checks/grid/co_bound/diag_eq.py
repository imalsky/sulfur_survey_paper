"""Which layer and species set the bound on one draw's equilibrium seed or stage-1 column (diagnostic).

python scratch/co_bound/diag_eq.py SPEC Tirr,log10kappa,log10gamma,Tint [lnKzz] [--solve]
"""

import sys
from dataclasses import replace

import numpy as np

from retrieval_framework import config_schema as C
from retrieval_framework.run_setup import export_runtime, load_spec

spec = load_spec(sys.argv[1])
export_runtime(
    replace(
        spec.runtime,
        solver="fast",
        xla_flags="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1",
        gpu_memory_fraction=None,
        bt_buffers=None,
    )
)
cfg = spec.cfg
C.export_network(cfg)
from vulcan_forward import vulcan_chem  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import tp_profile  # noqa: E402

tpm = tp_profile.build_tp_model(cfg)
chem = vulcan_chem.build_chem_model(cfg.profile(), tp_eval=tpm.eval, n_tp_params=4, chem_extras=("s_o",))
tp = [float(x) for x in sys.argv[2].split(",")]
lnkzz = float(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith("--") else 0.0
th = jnp.asarray([0.0, 0.0, lnkzz, 0.0] + tp)
y = np.asarray(chem.prep_pv(th).y_ini)
cols = [("equilibrium", y)]
if "--solve" in sys.argv:
    y1, cd = chem.converged_y(th, return_conv_diag=True, allow_uncertified=True)
    print("stage 1 certified", bool(cd.conv_normal), "accept", int(cd.accept_count))
    cols.append(("stage1", np.asarray(y1)))
compo = np.asarray(chem.compo_array, float)
al = list(chem.atom_list)
nO = compo[:, al.index("O")]
cm = compo[:, al.index("C")] > 0
sm = compo[:, al.index("S")] > 0
om = (nO > 0) & np.logical_not(cm)
names = {v: k for k, v in chem.sidx.items()}
p = np.asarray(chem.p_bar)
T = np.asarray(tpm.eval(jnp.asarray(tp), jnp.asarray(p)))
for lab0, yy in cols:
    print("==", lab0)
    for s in (-4.605, 0.0, 4.605):
        ys = yy * np.exp(s * sm)[None, :]
        oc = (ys * nO * cm).sum(1)
        oo = (ys * nO * om).sum(1)
        r = oo / oc
        k = int(np.argmin(r))
        print(f"s_o {s:+.2f} bound {np.log1p(r[k]):+.4f} layer {k} p {p[k]:.2e} bar T {T[k]:.0f} K")
        for lab, m in (("C-bearing O", cm), ("O-only", om)):
            c = ys[k] * nO * m
            top = np.argsort(c)[::-1][:5]
            print("   ", lab, [(names[i], f"{c[i] / c.sum():.3f}") for i in top])
        ctot = ys[k] * compo[:, al.index("C")]
        top = np.argsort(ctot)[::-1][:4]
        print("    carbon", [(names[i], f"{ctot[i] / ctot.sum():.3f}") for i in top])
        if s == 0.0:
            idx = np.linspace(0, len(p) - 1, 10).astype(int)
            print(
                "    profile p, T, bound:", [(f"{p[i]:.0e}", int(T[i]), round(float(np.log1p(r[i])), 3)) for i in idx]
            )
