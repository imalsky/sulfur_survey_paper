"""One-off: the smoke pipeline with cloud_model 'mie', through the real chemistry and RT."""

import dataclasses
import time

import numpy as np

from retrieval_framework import run_setup as R

spec = R.load_spec("runs/w39b_smc_retrieval/smoke.yaml")
import jax

jax.config.update("jax_enable_x64", True)
from retrieval_framework import constants, pipeline as P

cfg = dataclasses.replace(
    spec.cfg,
    cloud_model="mie",
    mie_species="SiO2_alpha",
    mie_ln_sigma=0.5,
    prior_log10X_mie=(-10.0, -2.0),
    prior_log10r_mie=(-3.0, 1.0),
    truth_log10X_mie=-5.0,
    truth_log10r_mie=-2.0,
    prior_log10kappa_cloud=None,
    prior_cloud_alpha=None,
    truth_log10kappa_cloud=None,
    truth_cloud_alpha=None,
)
t0 = time.time()
pipe = P.build_pipeline(cfg)
pipe.set_observations(np.zeros(pipe.n_bin), np.ones(pipe.n_bin))
print("names", pipe.names, "n_cloud", pipe.n_cloud, f"build {time.time() - t0:.0f} s")
theta = pipe.theta_truth
lnR0, cloud, lnM = pipe.rt_args(theta)
print("cloud block at truth", np.asarray(cloud))
depth, aux, ok = pipe.fwd.native_depth_aux(theta[: pipe.n_chem_tp], lnR0, cloud, lnM)
depth = np.asarray(depth)
vmr, vmr_h2, vmr_he, T_art, mmw = aux
rt = pipe.fwd.rt
clear = np.asarray(rt.transmission_depth_r(vmr, vmr_h2, T_art, mmw, lnR0, vmr_he=vmr_he, lnM=lnM))
thin = np.asarray(
    rt.transmission_depth_r(vmr, vmr_h2, T_art, mmw, lnR0, vmr_he=vmr_he, lnM=lnM, aerosol=np.array([-30.0, -2.0]))
)
direct = np.asarray(
    rt.transmission_depth_r(vmr, vmr_h2, T_art, mmw, lnR0, vmr_he=vmr_he, lnM=lnM, aerosol=np.array([-5.0, -2.0]))
)
big = np.asarray(
    rt.transmission_depth_r(vmr, vmr_h2, T_art, mmw, lnR0, vmr_he=vmr_he, lnM=lnM, aerosol=np.array([-5.0, 0.0]))
)
print("pipeline against direct aerosol=[-5,-2], max |diff|:", float(np.abs(depth - direct).max()))
print("r = 1 um against r = 0.01 um, ppm: min %.1f max %.1f" % (1e6 * (big - direct).min(), 1e6 * (big - direct).max()))
print("certified", bool(ok), "finite", bool(np.all(np.isfinite(depth))), "nband", depth.size)
print("cloud minus clear, ppm: min %.1f max %.1f" % (1e6 * (depth - clear).min(), 1e6 * (depth - clear).max()))
print("X=1e-30 against no aerosol, max |diff|:", float(np.abs(thin - clear).max()))
U = pipe.sample_prior_u(jax.random.PRNGKey(0), 2)
Y0, refs0 = P._blank_state(pipe, 2)
L, _Y, _refs, st = jax.jit(pipe._make_batch_eval("cold"))(U, Y0, refs0, np.ones(2, bool))
print(
    "batched cold likelihood:",
    np.asarray(L),
    "certified",
    np.asarray(st.conv_ok),
    "kept",
    np.asarray(L) > constants.REJECT_BELOW,
)
print(f"total {time.time() - t0:.0f} s")
