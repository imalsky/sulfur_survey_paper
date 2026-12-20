"""Step 2: quadratic limb darkening on our published-grid bins for the cases of the paper.

Sing et al. 2024 Methods (FIREFLy): 3D Stagger model coefficients (Magic et al. 2015) through ExoTiC-LD, q1 and q2
offset by -0.0378 and +0.175 (fitted on their light curves), then held fixed. The Stagger node on disk is 4500 K,
log g 4.5, [M/H] 0 (host 4425 K, 4.633, 0.02; no download); their node and mu_min are not stated, so mu_min 0.1
(ExoTiC-LD and Eureka! default) and 0.0 are both written. A Stagger q1 below 0.0378 would be clipped at 0 (counted).

usage: s2_ld.py   (writes logs/ld_coeffs.csv, logs/s2_ld.log)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

log = open(fl.LOGS / "s2_ld.log", "w")
rows = []
for det in ("nrs1", "nrs2"):
    lc = fl.load(det)
    wave = 0.5 * (lc["wave_low"] + lc["wave_hi"])
    out = pd.DataFrame({"det": det, "ch": np.arange(len(wave)), "wave": wave})
    sets = {"mps1_prod": lc["ld_quad"], "stagger_mu01": fl.stagger_u(lc, 0.1), "stagger_mu00": fl.stagger_u(lc, 0.0)}
    for mu in ("01", "00"):
        q = fl.u_to_q(sets[f"stagger_mu{mu}"]) + np.array(fl.Q_OFFSET_SING)
        n_clip = int(np.sum((q < 0) | (q > 1)))
        sets[f"sing_mu{mu}"] = fl.q_to_u(np.clip(q, 0, 1))
        print(f"{det} sing_mu{mu}: {n_clip} q values clipped to [0, 1]", file=log)
    for name, u in sets.items():
        q = fl.u_to_q(u)
        out[f"{name}_u1"], out[f"{name}_u2"], out[f"{name}_q1"], out[f"{name}_q2"] = u[:, 0], u[:, 1], q[:, 0], q[:, 1]
        msg = (
            f"{det} {name:13s}: q1 {q[0, 0]:.4f} .. {q[-1, 0]:.4f}, q2 {q[0, 1]:.4f} .. {q[-1, 1]:.4f}; "
            f"u1 {u[0, 0]:.4f} .. {u[-1, 0]:.4f}, u2 {u[0, 1]:.4f} .. {u[-1, 1]:.4f}"
        )
        print(msg)
        print(msg, file=log)
    rows.append(out)
pd.concat(rows).to_csv(fl.LOGS / "ld_coeffs.csv", index=False)
log.close()
