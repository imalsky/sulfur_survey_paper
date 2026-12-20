"""HD189733b_F444W: the white-light fits of the driver run and of the longer-chain trial, read from their saved files.

usage (Eureka! Python, -E -s): white_chain.py RUN_DIR NWALKERS NKEPT [RUN_DIR NWALKERS NKEPT ...]

RUN_DIR is the Eureka! Stage 5 folder that holds S5_emcee_fitparams_white.csv (or _ch<N>.csv for a channel). Prints
each fit's medians and errors, its BIC (white_fit.white_bic, white light only), the kept chain over the integrated
autocorrelation time for the whole chain (reduce.chain_over_tau) and per parameter, and the residual screen.
"""

import glob
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "code" / "reduction_pipeline"))
import emcee  # noqa: E402
from reduce import chain_over_tau  # noqa: E402
from white_fit import residual_screen, white_bic  # noqa: E402

TIME_OFFSET_BMJD = 59816.0  # the white-light fits' time_offset (their control files)

args = sys.argv[1:]
for run_dir, nwalkers, nkept in zip(args[0::3], map(int, args[1::3]), map(int, args[2::3]), strict=True):
    params = glob.glob(os.path.join(run_dir, "S5_emcee_fitparams_*.csv"))
    if len(params) != 1:
        raise FileNotFoundError(f"expected one fit table in {run_dir}, found {params}")
    white = params[0].endswith("_white.csv")
    print(f"== {run_dir}")
    table = pd.read_csv(params[0]).set_index("Parameter")
    for name, r in table.iterrows():
        print(f"  {name:13s} {r['50th']:.7g}  -{r['50th'] - r['16th']:.3g} +{r['84th'] - r['50th']:.3g}")
    samples = params[0].replace("fitparams", "samples").replace(".csv", ".h5")
    with h5py.File(samples, "r") as f:
        keys = [k for k in f if k != "sample"]
        flat = np.stack([np.asarray(f[k][:], dtype=np.float64) for k in keys], axis=1)
    chain = flat.reshape(-1, nwalkers, flat.shape[1])
    tau = emcee.autocorr.integrated_time(chain, tol=0)
    print(f"  kept steps {chain.shape[0]}, chain over tau {chain_over_tau(samples, nwalkers, nkept):.2f}")
    print(
        "  per parameter (chain over tau; tau in steps): "
        + ", ".join(f"{k} {chain.shape[0] / t:.1f} ({t:.0f})" for k, t in zip(keys, tau, strict=True))
    )
    if white:
        print(f"  BIC {white_bic(run_dir, len(table)):.2f}")
        print(f"  residual screen {residual_screen(run_dir, 'nrcalong', TIME_OFFSET_BMJD)}")
