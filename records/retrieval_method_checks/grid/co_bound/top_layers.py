"""Top-layer oxygen budget and the engine's start test on one stage-1 column (diagnostic).

python scratch/co_bound/top_layers.py SPEC Tirr,log10kappa,log10gamma,Tint lnKzz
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
lnkzz = float(sys.argv[3])
th = jnp.asarray([0.0, 0.0, lnkzz, 0.0] + tp)
y, cd = chem.converged_y(th, return_conv_diag=True, allow_uncertified=True)
y = np.asarray(y)
print("certified", bool(cd.conv_normal), "accept", int(cd.accept_count), "reason", int(cd.termination_reason))
compo = np.asarray(chem.compo_array, float)
al = list(chem.atom_list)
nO = compo[:, al.index("O")]
cm = compo[:, al.index("C")] > 0
om = (nO > 0) & np.logical_not(cm)
M = y.sum(axis=1)
p = np.asarray(chem.p_bar)
o_tot = (y * nO).sum(1) / M
oc = (y * nO * cm).sum(1) / M
oo = (y * nO * om).sum(1) / M
k_ref = int(np.argmin(np.abs(np.log10(p) + 3.0)))
print("negative densities:", int((y < 0).sum()), "min density", float(y.min()))
print(f"1 mbar (layer {k_ref}): O/M {o_tot[k_ref]:.3e} OO/M {oo[k_ref]:.3e} OC/M {oc[k_ref]:.3e}")
for k in np.argsort(p)[:8]:
    print(f"layer {k} p {p[k]:.2e} bar: O/M {o_tot[k]:.3e} OO/M {oo[k]:.3e} OC/M {oc[k]:.3e} OO/OC {oo[k] / oc[k]:.3e}")
print("bound", float(chem.co_bz_margin(y)))
for c_o in (0.002, 0.05, 0.24):
    ok = bool(chem.warm_start_ok(th.at[1].set(c_o), jnp.asarray(y), 0.0, 0.0, 0.0))
    print(f"warm_start_ok at c_o {c_o}: {ok}")
