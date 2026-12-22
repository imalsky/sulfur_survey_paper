"""Native F322W2 depths of posterior rows, and the change for each absorber, RT only on CPU: writes native.npz as it goes."""
import json, time
from dataclasses import fields
from pathlib import Path
import numpy as np
from retrieval_framework import config_schema as C
RUN = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/runs/hd189733b_all_nautilus")
OUT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/excess/native.npz")
EXTRA = ["CH3", "CH", "N2O", "NH", "NO", "OH", "H2O2", "NS"]
d = json.loads((RUN / "config.json").read_text())
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in d.items() if k in {f.name for f in fields(C.Config)}}
kw.update(out_dir=Path(d["out_dir"]), obs_dir=Path(d["obs_dir"]), molecules=tuple(d["molecules"]) + tuple(EXTRA), combo=("F322W2",),
          obs_products={"F322W2": tuple(d["obs_products"]["F322W2"])}, nu_min=2440.0, nu_max=4200.0, obs_wl_lo=2.44, obs_wl_hi=4.05, infer_offsets=False)
cfg = C.Config(**kw)
C.export_network(cfg)
import jax, jax.numpy as jnp
from retrieval_framework import retrieval_forward as F
t0 = time.time()
fwd = F.build_retrieval_forward(cfg)
r, s = np.load(RUN / "rows.npz"), np.load(RUN / "spectra.npz")
names = list(r["names"]); ix = names.index
nct = d["n_chem_tp"]
print("build", round(time.time() - t0), names, "species", len(fwd._mol_cols), flush=True)
wl = 1e4 / np.asarray(fwd.nu_grid if hasattr(fwd, "nu_grid") else fwd.rt.nu_grid)
print("bands", len(wl), wl.min(), wl.max(), flush=True)
aux_j = jax.jit(fwd.aux_from_y)
rt = jax.jit(lambda aux, l, c, m: fwd.rt_depth(aux, l, c, m))
best = int(np.argmax(r["log_l"]))
rng = np.random.default_rng(0)
rows = [best] + list(rng.choice(len(r["iw"]), 5, p=r["iw"] / r["iw"].sum()))
save = dict(wl=wl, rows=np.array(rows), mu=s["mu"][rows], theta=r["theta"][rows])
def go(j, change=None):
    th = r["theta"][j]
    aux = aux_j(jnp.asarray(r["Y"][j]), jnp.asarray(th[:nct]))
    vmr = dict(aux[0])
    if change: change(vmr)
    c = jnp.asarray([th[ix("log10kappa_cloud")], th[ix("cloud_alpha")]])
    t = time.time(); out = np.asarray(rt((vmr, *aux[1:]), th[ix("lnR0")], c, th[ix("lnM")])); return out, time.time() - t, vmr
def zero_extra(v):
    for k in EXTRA: v[k] = v[k] * 0
base, dt, vm = go(best, zero_extra); save["base"] = base; print("first", round(dt), flush=True)
save["mol"] = np.array(list(vm)); save["vmr_mbar"] = np.array([float(np.asarray(vm[k])[len(vm[k]) // 2]) for k in vm]); np.savez(OUT, **save)
for k in vm:  # each absorber: +1e-7 (new) or +10% of its own, then removed / raised to 1e-6 constant
    def ch(v, k=k):
        zero_extra(v); v[k] = v[k] * 1.1 if k in ("H2O", "CO2", "CO", "CH4", "H2S") else v[k] + 1e-7
    save["d_" + k], dt, _ = go(best, ch); print(k, round(dt, 1), "max change %.1f ppm" % (np.abs(save["d_" + k] - base).max() * 1e6), flush=True); np.savez(OUT, **save)
more = [base]
for j in rows[1:]:
    more.append(go(j, zero_extra)[0]); save["native"] = np.array(more); np.savez(OUT, **save)
print("DONE", round(time.time() - t0), flush=True)
