"""Check the exp_uniform prior on C/O of the retrieval.

Maps uniform draws through the prior transform and tests them against a uniform distribution in C/O (KS test),
evaluates the transform at the endpoints, checks that the log prior density integrates to 1 and matches a histogram of
the mapped draws, and repeats the endpoint test in float32.
"""

import os, sys

os.environ["JAX_PLATFORMS"] = "cpu"
sys.dont_write_bytecode = True
import numpy as np, jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
from types import SimpleNamespace
from retrieval_framework import pipeline as P
from retrieval_framework.config_schema import ParamSpec
from retrieval_framework import run_nautilus as RN

lo, hi = -3.08922261664133, 0.24
base = 0.00295 / 0.00537
print("C/O edges", base * np.exp(lo), base * np.exp(hi), "baseline", base)
f, _ = P.make_uspace(
    [
        ParamSpec("c_o", "c_o", "exp_uniform", lo, hi, 0.0, "chem"),
        ParamSpec("lnZ", "z", "uniform", -4.6, 4.6, 0.0, "chem"),
    ],
    jnp.float64,
)
rng = np.random.default_rng(1)
z = rng.uniform(size=(400000,))
u = np.log(z) - np.log1p(-z)
th = np.asarray(jax.vmap(f)(jnp.stack([jnp.asarray(u), jnp.asarray(u)], 1)))
co = base * np.exp(th[:, 0])
from scipy.stats import kstest

a, b = base * np.exp(lo), base * np.exp(hi)
print("KS vs uniform(C/O):", kstest((co - a) / (b - a), "uniform"))
print("min/max", co.min(), co.max())
# endpoints
for zz in [0.0, 1e-16, 1e-6, 0.5, 1 - 1e-6, 1.0 - 1e-16]:
    uu = np.log(zz) - np.log1p(-zz) if 0 < zz < 1 else (-800.0 if zz == 0 else 800.0)
    print(zz, float(f(jnp.asarray([uu, 0.0]))[0]))
# density
grid = np.linspace(lo, hi, 2000001)
pipe = SimpleNamespace(prior_types=["exp_uniform"], param_prior_lo=np.asarray([lo]), param_prior_hi=np.asarray([hi]))
lp = RN._log_box_prior(pipe, grid[:, None])
print("integral of exp(log_prior) dtheta:", np.trapz(np.exp(lp), grid))
# consistency: histogram of mapped theta vs density
h, e = np.histogram(th[:, 0], bins=20, range=(lo, hi), density=True)
c = 0.5 * (e[1:] + e[:-1])
print("max rel dev hist vs density:", np.max(np.abs(h / np.exp(RN._log_box_prior(pipe, c[:, None])) - 1)))
print("float32 test:")
f32, _ = P.make_uspace([ParamSpec("c_o", "c_o", "exp_uniform", lo, hi, 0.0, "chem")], jnp.float32)
for zz in [1e-7, 0.5, 1 - 1e-7]:
    uu = np.log(zz) - np.log1p(-zz)
    print(zz, float(f32(jnp.asarray([uu], jnp.float32))[0]))
