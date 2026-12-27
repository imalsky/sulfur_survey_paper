"""Spectra of the best saved rows of a planet with one sulfur gas taken out.  python gone.py PLANET   (after spectra.py)"""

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
N_BASE, N_ROWS = 1200, 1200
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


z = np.load(ROOT / f"scratch/excess/out/{planet}.npz")
if not np.allclose(z["iw"], iw):
    raise RuntimeError(f"{planet}: the rows are not those of the saved spectra")
lw = np.log(iw) - r["log_l"][pick] + np.nan_to_num(z["ln_like"], nan=-np.inf)  # weight for today's spectrum
use = np.sort(np.argsort(-lw)[:N_ROWS])
names = (
    list(pipe.fwd.chem.species)
    if hasattr(pipe.fwd.chem, "species")
    else __import__("json").load(open(Path(__file__).with_name("species.json")))["species"]
)
out = {}
for m in ("CS2", "SO2", "H2S"):
    y = Y[use].copy()
    y[..., names.index(constants.MOLECULES[m]["vulcan"])] = 0
    out[m] = depths(y, TH[use])
check = np.abs(depths(Y[use[:4]], TH[use[:4]]) - z["mu"][use[:4]]).max() * 1e6
np.savez(ROOT / f"scratch/excess/gone_all/{planet}.npz", use=use, **out)
print(
    f"SAVED {planet}, repeat of the saved spectra within {check:.4f} ppm, {(time.time() - t0) / 60:.1f} min", flush=True
)
