"""ln L of posterior draws with chosen rate constants multiplied by a factor and the chemistry solved again.

Run in the vulcan-retrieval checkout, on one GPU, on the columns solve.py saved. A solve continues from the saved column
of the same draw, at solve.py's tolerances (TOL tight) or the run's own (TOL run). A thermal factor multiplies a reaction and its reverse alike (fixed
equilibrium constant), a photolysis factor its J in every layer.

    python scratch/rate_errors/perturb.py CASE COLUMNS JOBS OUT LANES TOL     JOBS: npz with draw [n], ln_f [n, nr + 1] and, for
    parameters other than the draw's own, theta [n, 14]. With theta0 and y0 in it (planet.py) a solve starts from
    that column instead, and COLUMNS and draw are not read.
"""

import dataclasses
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C, provenance
from retrieval_framework.nautilus_report import config_from_json

TIGHT = {"yconv_cri": 1e-3, "yconv_min": 1e-3, "rtol": 0.05, "count_max": 8000}  # solve.py's, with a lower cap
DEEP = TIGHT | {"yconv_cri": 1e-5, "yconv_min": 1e-5, "count_max": 12000}  # to see whether a tight column still drifts
RUN = {"count_max": 10000}  # the run's own tolerances and cap

RT_BATCH = 4  # spectra computed at once; the run's 16 need 19 GB beside the solver
NARROW = (120, 40)  # lane counts the last slow solves continue on
N_ROWS = 1191  # rows of the network's rate table, the unused row 0 included
case, columns, jobs, out, lanes = sys.argv[1], Path(sys.argv[2]), np.load(sys.argv[3]), Path(sys.argv[4]).resolve(), int(sys.argv[5])
run = Path("output/survey", f"{case}_all_nautilus").resolve()
work = out.with_suffix(".cfg")
work.mkdir(parents=True, exist_ok=True)
cfg = config_from_json(run / "config.json")
name = provenance.write_case_variant(cfg.vulcan_cfg_name, work / "vulcan_cfg.yaml", **{"tight": TIGHT, "run": RUN, "deep": DEEP}[sys.argv[6]])
cfg = dataclasses.replace(
    cfg,
    vulcan_cfg_name=str(name),
    out_dir=work,
    obs_dir=Path("data/survey", Path(cfg.obs_dir).name).resolve(),
    cold_lanes=1,
)
C.export_network(cfg)
os.environ["VULCAN3_SOLVER"] = "fast"
import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from vulcan3 import _runners  # noqa: E402

make_photo = _runners._make_photo_branch


def scaled_photo(static):
    """The runner's photolysis step, its rates then multiplied by the lane's own factors.

    The factors ride in the carry field of the water saturation density, which no step reads without condensation.
    """
    branch = make_photo(static)
    fixed = np.asarray(static.branch_re_idx)[np.asarray(static.branch_active, bool)]
    warm = np.asarray(static.branch_T_re_idx)[np.asarray(static.branch_T_active, bool)]
    rows = np.unique(np.concatenate([fixed, warm]))

    def scaled(s, *a):
        new, f = branch(s, *a), s.pv.c_h2o_sat
        return new if f.shape != (N_ROWS,) else new._replace(k_arr=new.k_arr.at[rows].multiply(f[rows, None]))

    return scaled


_runners._make_photo_branch = scaled_photo
from retrieval_framework import pipeline as P  # noqa: E402

pipe = P.build_pipeline(cfg)
post, obs = np.load(run / "nautilus_posterior.npz"), np.load(run / "observations.npz")
pipe.set_observations(obs["depth"], obs["sigma"])
nui = P.make_nuisance_marginal(cfg, pipe.groups, pipe.obs["group"], obs["correlation"])  # the run's own errors
if [str(g) for g in obs["group"]] != [str(g) for g in pipe.obs["group"]]:
    raise RuntimeError("the bins of the run and of the data files are in different order")
chem = pipe.fwd.chem
integ = chem._integ
seeded_prep = chem.run_diag.__self__.setup.seeded_prep
if integ.config.use_condense:
    raise RuntimeError("use_condense is on: the carry field that holds the factors is in use")


def start(job):
    theta, theta0, y0, f = job
    refs = pipe._comp_refs(theta0[None])[0]  # the composition of the column it starts from
    init, atm = seeded_prep(theta[: pipe.n_chem_tp], y0, refs[0], refs[1], refs[2])
    return init._replace(k_arr=init.k_arr * f[:, None], pv=init.pv._replace(c_h2o_sat=f)), atm


@jax.jit
def solve(theta, theta0, y0, f):
    done = integ.run_queue(start, (theta, theta0, y0, f), lanes, lambda s: (s.y, s.accept_count, chem.conv_normal_at_exit(s), s.longdy), compact=NARROW)
    return done[0]


def log_l(mu):
    return nui.log_marginal(nui.stats(mu, pipe.obs_depth_jax, pipe.obs_sigma_jax), pipe.obs_sigma_jax)


log_l_all = jax.jit(jax.vmap(log_l))
own_start = "y0" in jobs
base = {} if own_start else {i: pickle.loads((columns / f"{case}_{i:03d}.pkl").read_bytes()) for i in np.unique(jobs["draw"])}
t0 = time.time()
theta0 = jnp.asarray(jobs["theta0"] if own_start else np.array([base[i]["theta"] for i in jobs["draw"]]))
theta = jnp.asarray(jobs["theta"]) if "theta" in jobs else theta0
y0 = jnp.asarray(jobs["y0"] if own_start else np.array([base[i]["final"].y for i in jobs["draw"]]))
y, steps, ok, longdy = solve(theta, theta0, y0, jnp.exp(jnp.asarray(jobs["ln_f"])))
ok = np.asarray(ok)
print(f"{ok.size} solves in {time.time() - t0:.0f} s, certified {ok.sum()}, median steps {np.median(steps):.0f}", flush=True)
saved = {"ok": ok, "longdy": np.asarray(longdy), "steps": np.asarray(steps), "y": np.asarray(y, np.float32)}
np.savez(out.with_suffix(".y.npz"), **saved)  # the solves are the expensive part: kept if the spectra fail
part = [slice(i, i + RT_BATCH) for i in range(0, ok.size, RT_BATCH)]
mu = np.concatenate([np.asarray(pipe.observed_depth_from_y_jit(y[p], theta[p])) for p in part])
np.savez(out, ln_l=np.asarray(log_l_all(jnp.asarray(mu))), mu=mu, **saved)
