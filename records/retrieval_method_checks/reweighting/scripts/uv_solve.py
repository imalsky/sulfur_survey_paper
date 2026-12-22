"""Re-solve picked posterior rows of a run warm under other stellar UV files, and cold under one of them.

    python uv_solve.py NAME N_ROWS VARIANT [cold | I/K]      from the vulcan-retrieval root; I/K: every K-th row from I

Reads rows/<NAME>.npz, rows/<NAME>.config.json and uv/<NAME>/<variant>.txt beside this file; writes
uv/<NAME>/<variant>.npz: log L, certificate, binned depths and mixing ratios of the main molecules, for the same random
rows under every variant. Each variant is a whole vulcan3 config that differs from the run's only in ``sflux_file``.
"""
import json
import sys
import time
from dataclasses import fields, replace
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, provenance

HERE = Path(__file__).resolve().parent
OLD = {"infer_lnM": False, "c_o_prior_shape": "linear"}  # what the earlier runs used, before these keys existed
SAVE_SPECIES = ("SO2", "H2S", "SO", "SH", "S2", "COS", "CO2", "CH4", "CO", "H2O", "NH3", "HCN", "OH", "H")
name, n_rows, variant, last = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4] if sys.argv[4:] else ""
mode, chunk = "cold" if last == "cold" else "warm", tuple(map(int, last.split("/"))) if "/" in last else (0, 1)
uv = HERE / "uv" / name
r = np.load(HERE / "rows" / f"{name}.npz")
pick = np.sort(np.random.default_rng(0).choice(len(r["log_l"]), min(n_rows, len(r["log_l"])), replace=False))[chunk[0] :: chunk[1]]

d = json.loads((HERE / "rows" / f"{name}.config.json").read_text())
names = {f.name for f in fields(C.Config)}
kw = {k: tuple(v) if isinstance(v, list) else v for k, v in {**OLD, **d}.items() if k in names}
kw.update(out_dir=uv, obs_dir=Path(d["obs_dir"]))
base_cfg = C.Config(**kw)
C.export_network(base_cfg)
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

obs = np.load(HERE / "rows" / f"{name}.obs.npz")
todo = [(variant, mode)]
all_rows = pick
PARTIAL = str(r["names"][0]) == "p0"  # rows of an unfinished run: theta is filled from u below
for v, mode in todo:
    out = uv / f"{v}{'_cold' if mode == 'cold' else ''}{f'_c{chunk[0]}' if chunk[1] > 1 else ''}.npz"
    if out.is_file():
        print("have", out.name, flush=True)
        continue
    t0 = time.time()
    pick = all_rows if mode == "warm" else all_rows[::2]  # half the rows cold: does the start matter under this UV?
    case = provenance.write_case_variant(base_cfg.vulcan_cfg_name, uv / f"{v}{chunk[0]}.yaml", sflux_file=str(uv / f"{v}.txt"))
    pipe = P.build_pipeline(replace(base_cfg, vulcan_cfg_name=str(case)))
    if not np.allclose(np.asarray(pipe.obs["wl"]), obs["wl"], rtol=0, atol=1e-9) or (not PARTIAL and list(pipe.names) != list(r["names"])):
        raise RuntimeError("bins or parameters are not the run's")
    missing = [s for s in SAVE_SPECIES if s not in pipe.fwd.chem.sidx]
    if missing:
        raise KeyError(f"not in the network: {missing}")
    pipe.set_observations(obs["depth"], obs["sigma"])
    th = np.asarray(jax.vmap(pipe.theta_from_u)(jnp.asarray(r["u"][pick])))
    if not PARTIAL:
        print("theta(u) against the saved theta, max |d|", np.abs(th - r["theta"][pick]).max(), flush=True)
    ev = pipe.fwd.rt.jit(pipe._make_batch_eval(mode))
    U, Y0 = jnp.asarray(r["u"][pick]), jnp.asarray(r["Y"][pick])
    L, Y, _, st = ev(U, Y0, jnp.asarray(r["refs"][pick]), np.ones(len(pick), bool))
    L, Yn, ok = np.asarray(L), np.asarray(Y), np.asarray(st.conv_ok)
    t1 = time.time()
    mu = np.concatenate([np.asarray(pipe.observed_depth_from_y_jit(Y[i : i + 48], jnp.asarray(th[i : i + 48])))
                         for i in range(0, len(pick), 48)])
    ymix = Yn / Yn.sum(-1, keepdims=True)
    np.savez(out, pick=pick, logL=L, ok=ok, acc=np.asarray(st.acc), reason=np.asarray(st.reason), mu=mu,
             theta=th, names=np.array(pipe.names), species=np.array(SAVE_SPECIES), ymix=ymix[:, :, [pipe.fwd.chem.sidx[s] for s in SAVE_SPECIES]].astype(np.float32))
    dl = (L - r["log_l"][pick])[ok]
    print(f"{v} {mode}: certified {ok.sum()}/{len(pick)}, log L minus the run's: median {np.median(dl):+.3f}, "
          f"16-84 {np.percentile(dl, 16):+.3f} {np.percentile(dl, 84):+.3f}; solve {t1 - t0:.0f} s, all {time.time() - t0:.0f} s", flush=True)
    del pipe, ev, Y, st
    jax.clear_caches()
