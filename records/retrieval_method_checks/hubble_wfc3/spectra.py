"""Depths of a finished run's saved rows on the Tsiaras et al. 2018 WFC3 bins, and d depth / d lnR0. Test only.

python spectra.py NAME [full N]     full: the run's whole band with its own bins, first N rows, to check the narrow band
"""

import json
import sys
import time
from dataclasses import fields
from pathlib import Path

import numpy as np

CHECKS = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks")
REPO = CHECKS.parents[1]
HERE = REPO / "scratch/hubble_test"
sys.path.insert(0, str(CHECKS / "exact"))
from exact_spectra import DLNR0, write_bins

name = sys.argv[1]
full = int(sys.argv[3]) if len(sys.argv) > 2 else 0
from retrieval_framework import config_schema as C

run = CHECKS / "runs" / name
d = json.loads((run / "config.nas.json").read_text())
t = np.loadtxt(HERE / "t18/spectra" / f"spectra__{name.split('_')[0]}_low.txt")
obs = HERE / "obs" / (name + ("_full" if full else ""))
obs.mkdir(parents=True, exist_ok=True)
rp = np.sqrt(t[:, 1])
e = t[:, 2] / (2 * rp)
(obs / "WFC3.csv").write_text(
    ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n"
    + "".join(
        f"{i},{w},{w - x / 2},{w + x / 2},{r},{q},{q}\n" for i, (w, x, r, q) in enumerate(zip(t[:, 0], t[:, 3], rp, e))
    )
)
if full:
    import shutil

    src = write_bins(name, d) if not (CHECKS / "exact/obs" / name).exists() else CHECKS / "exact/obs" / name
    for f in src.glob("*.csv"):
        shutil.copy(f, obs / f.name)
    d["obs_products"] = {**d["obs_products"], "WFC3": ["WFC3.csv"]}
    d["combo"] = [*d["combo"], "WFC3"]
else:
    d |= {"obs_products": {"WFC3": ["WFC3.csv"]}, "combo": ["WFC3"], "offset_reference": "WFC3", "nu_min": 5900.0}
kw = {
    k: tuple(v) if isinstance(v, list) else v
    for k, v in ({"infer_lnM": False, "c_o_prior_shape": "linear"} | d).items()
    if k in {f.name for f in fields(C.Config)}
}
same = (REPO / d["vulcan_cfg_name"]).read_bytes() == (run / "vulcan_cfg.yaml").read_bytes()
kw.update(
    vulcan_cfg_name=d["vulcan_cfg_name"] if same else str(run / "vulcan_cfg.yaml"), out_dir=HERE / "out", obs_dir=obs
)
cfg = C.Config(**kw)
C.export_network(cfg)
import jax.numpy as jnp
from retrieval_framework import pipeline as P

key = name.split("_")[0]
r = np.load(HERE / "out" / f"{key}_pick.npz")
p = P.build_pipeline(cfg)
n = full or len(r["Y"])
perm = np.random.default_rng(1).permutation(len(r["Y"]))  # so the rows with an exact derivative are a fair sample
Y = r["Y"][perm][:n]
assert list(r["names"]) == list(p.names)
th = r["th"][perm][:n]
b = 64 if jnp.zeros(1).device.platform == "gpu" else 16
n_h = n if full else min(n, 640)  # rows with an exact derivative; combine.py fits the rest


def depths(x):
    """Return the depths of the rows at parameters ``x``."""
    q = [np.minimum(np.arange(i, i + b), n - 1) for i in range(0, n, b)]
    out = []
    for k, j in enumerate(q):
        out.append(np.asarray(p.observed_depth_from_y_jit(jnp.asarray(Y[j]), jnp.asarray(x[j])), float))
        if k % 20 == 1:
            print(name, k * b, n, f"{time.time() - t0:.0f} s", flush=True)
    return np.concatenate(out)[:n]


t0 = time.time()
mu = depths(th)
th_all = th
np.savez(
    HERE / "out" / f"{key}{'_full' if full else ''}_wfc3.npz",
    mu=mu,
    wl=np.asarray(p.obs["wl"]),
    group=np.asarray(p.obs["group"]).astype(str),
)
n, Y, th = n_h, Y[:n_h], th[:n_h]
up = th.copy()
up[:, p.lnR0_idx] += DLNR0
np.savez(
    HERE / "out" / f"{key}{'_full' if full else ''}_wfc3.npz",
    mu=mu,
    dmu=(depths(up) - mu[:n_h]) / DLNR0,
    wl=np.asarray(p.obs["wl"]),
    group=np.asarray(p.obs["group"]).astype(str),
    perm=perm[: len(mu)],
    theta=th_all,
    names=np.array(p.names),
)
print(name, full, mu.shape, f"{time.time() - t0:.0f} s", "finite", np.isfinite(mu).all(1).sum(), flush=True)
