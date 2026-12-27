"""Spectra of saved fit rows of one planet with its full chemistry, and of a few of them with one more gas at a constant amount.

    python spectra.py PLANET      from the vulcan-retrieval root, workspace python, one GPU

Writes scratch/excess/out/PLANET.npz: ``mu`` of N_BASE posterior rows on the bins the fit uses now, and ``add`` [row, gas, amount, bin], the depth change
of N_ADD of them when a gas is added at each of AMOUNTS (mixing ratio) in every layer. ``amount_now`` is the fit's own log10 amount at 0.9 mbar.
"""

import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.run_setup import load_spec

ROOT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval")
RUNS = ROOT / "scratch/survey_checks/runs"
ROWS = {"hatp12b": "hatp12b_all_nautilus_partial", "hd189733b": "hd189733b_wide", "hd209458b": "hd209458b_all_nautilus_partial2",
        "wasp107b": "wasp107b_wide", "wasp39b": "wasp39b_wide"}  # fmt: skip
N_BASE, N_ADD = 1200, 6
AMOUNTS = 10.0 ** np.arange(-8, -1.9, 0.75)

planet = sys.argv[1]
n_base = int(sys.argv[2]) if len(sys.argv) > 2 else N_BASE
spec = load_spec(ROOT / f"runs/survey/{planet}_all.yaml")
from vulcan_forward import constants, exomolop

more = [m for m in constants.MOLECULES if m not in spec.cfg.molecules and exomolop.table_path(m).is_file()]
cfg = replace(spec.cfg, molecules=(*spec.cfg.molecules, *more), smc_rt_chunk=1)
C.export_network(cfg)
import jax
import jax.numpy as jnp
from retrieval_framework import pipeline as P

t0 = time.time()
pipe = P.build_pipeline(cfg)
now = np.load(ROOT / f"output/survey/{planet}_all_nautilus/observations.npz")
if not np.allclose(np.asarray(pipe.obs["wl"]), now["wl"], rtol=0, atol=1e-9):
    raise RuntimeError(f"{planet}: the pipeline's bins are not those of the finished run")
r = np.load(RUNS / ROWS.get(planet, f"{planet}_full") / "rows.npz")
rng = np.random.default_rng(1)
pick = np.sort(rng.choice(len(r["row"]), min(n_base, len(r["row"])), replace=False))
TH, Y, iw = r["theta"][pick], r["Y"][pick], r["iw"][pick]
if str(r["names"][0]) == "p0":  # these rows were saved in the sampler's coordinates
    TH = np.asarray(jax.vmap(pipe.theta_from_u)(jnp.asarray(r["u"][pick])), np.float64)
elif [str(k) for k in r["names"]] != list(pipe.names):
    raise RuntimeError(f"{planet}: the rows hold {r['names']}, the model {pipe.names}")
if TH.shape[1] != len(pipe.names):
    raise RuntimeError(f"{planet}: {TH.shape[1]} parameters in the rows, {len(pipe.names)} in the model")
BATCH = 6 if "MIRI" in cfg.combo else 24


def depths(y, th):
    out = []
    for i in range(0, len(th), BATCH):
        q = np.minimum(np.arange(i, i + BATCH), len(th) - 1)
        out.append(np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(y[q]), jnp.asarray(th[q])), np.float64))
        if i // BATCH % 20 == 0:
            print(planet, i, len(th), f"{(time.time() - t0) / 60:.1f} min", flush=True)
    return np.concatenate(out)[: len(th)]


mu = depths(Y, TH)
twice = depths(2 * Y[:4], TH[:4])
print(
    "largest change when every amount is doubled (0 if the code normalises), ppm:",
    np.abs(twice - mu[:4]).max() * 1e6,
    flush=True,
)
if not np.isfinite(mu).all(1).mean() > 0.9:
    raise RuntimeError(f"{planet}: {np.isfinite(mu).all(1).sum()} of {len(mu)} rows have a spectrum")
like = np.asarray(
    [
        pipe.nuisance.log_marginal(
            pipe.nuisance.stats(jnp.asarray(m), jnp.asarray(now["depth"]), jnp.asarray(now["sigma"])),
            jnp.asarray(now["sigma"]),
        )
        for m in mu
    ]
)
top = np.argsort(-like)[:: max(1, len(like) // 60)][:N_ADD]  # spread over the best fifth of the rows
names = (
    list(pipe.fwd.chem.species)
    if hasattr(pipe.fwd.chem, "species")
    else __import__("json").load(open(Path(__file__).with_name("species.json")))["species"]
)
ys, ths = [], []
for m in cfg.molecules:
    j = names.index(constants.MOLECULES[m]["vulcan"])
    for x in AMOUNTS:
        y = Y[top].copy()
        y[..., j] += x / (1 - x) * y.sum(-1)
        ys.append(y), ths.append(TH[top])
add = (
    depths(np.concatenate(ys), np.concatenate(ths))
    .reshape(len(cfg.molecules), len(AMOUNTS), len(top), -1)
    .transpose(2, 0, 1, 3)
    - mu[top][:, None, None]
)
np.savez(ROOT / f"scratch/excess/out/{planet}.npz", mu=mu, theta=TH, iw=iw, names=pipe.names, ln_like=like, top=top, add=add, gases=cfg.molecules, amounts=AMOUNTS,
         amount_now=np.array([[np.log10((Y[i][:, names.index(constants.MOLECULES[m]["vulcan"])] / Y[i].sum(-1))[50] + 1e-30) for m in cfg.molecules] for i in top]))  # fmt: skip
print(f"SAVED {planet} {(time.time() - t0) / 60:.1f} min", flush=True)
