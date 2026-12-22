"""Depths of the saved rows over the cloud grid of the 395-row file, RT only, on CPU: python cloud_rows.py I K [N_TIME]

Takes every K-th row of reweight/cloud_rows.npy from I; writes reweight/cloud/<I>.npz as it goes. Chemistry columns are the run's own.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from retrieval_framework import config_schema as C
from retrieval_framework.nautilus_report import config_from_json

SN = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/reweight")
RUN = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/runs/hd189733b_all_nautilus")
i0, k0, nt = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]) if sys.argv[3:] else 0
AL, KB, PIV = np.array([0.0, 1.5, 3.0, 4.5, 6.0]), np.array([-4.5, -3.7, -3.1, -2.6, -2.1, -1.6, -1.1, -0.5, 0.3]), 3.5
cfg = config_from_json(RUN / "config.json")
C.export_network(cfg)
import jax.numpy as jnp  # noqa: E402
from retrieval_framework import pipeline as P  # noqa: E402

t0 = time.time()
pipe = P.build_pipeline(cfg)
r, s = np.load(RUN / "rows.npz"), np.load(RUN / "spectra.npz")
print("build", round(time.time() - t0), flush=True)
B, ia, ik = 9, pipe.names.index("cloud_alpha"), pipe.names.index("log10kappa_cloud")
Y, TH = r["Y"], r["theta"]
f = lambda y, th: np.asarray(pipe.observed_depth_from_y_jit(jnp.asarray(y), jnp.asarray(th)), np.float64)
if nt:
    q = np.linspace(0, len(TH) - 1, B).astype(int)
    m = f(Y[q], TH[q])
    print("against the saved spectra, max ppm", np.abs(m - s["mu"][q]).max() * 1e6)
    t = time.time()
    for _ in range(nt):
        f(Y[q], TH[q])
    print(f"{(time.time() - t) / nt / B:.3f} s a spectrum", flush=True)
    sys.exit()
rows = np.load(SN / "cloud_rows.npy")[i0::k0]
out, t = [], time.time()
for n, j in enumerate(rows):
    th = np.repeat(TH[j][None], len(KB), 0)
    th[:, ik] = KB
    a = []
    for al in AL:
        T = th.copy()
        T[:, ia] = al
        T[:, ik] = KB - al * np.log10(3.5 / PIV)
        a.append(f(np.repeat(Y[j][None], len(KB), 0), T))
    out.append(np.stack(a))
    if n % 10 == 9 or n == len(rows) - 1:
        np.savez(SN / "cloud" / f"tmp{i0}.npz", row=rows[: n + 1], mu=np.stack(out), al=AL, kb=KB)
        (SN / "cloud" / f"tmp{i0}.npz").rename(SN / "cloud" / f"{i0}.npz")
        print(n + 1, len(rows), round(time.time() - t), flush=True)
print("DONE", flush=True)
