"""Write the package's matrix: 5 min blocks, central slow slope, and an independent error per bin (lib, versions.py, score.py)."""
from pathlib import Path

import numpy as np
import pandas as pd

import lib

SN = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise")
OUT = SN / "nas_package/data/survey/hd189b_shared_noise"
EXTRA = {"F322W2": 20e-6, "F444W": 6e-6}  # depth; medians of score.py
v = np.load(SN / "reweight/versions.npz")
parts = []
for g, s in EXTRA.items():
    tab = pd.read_csv(OUT / f"{g}_NRCALONG_R100.csv")
    assert np.allclose(tab["wave"], v[f"{g}_wl"], atol=1e-4)
    C = v[f"{g}_central"] + s**2 * np.eye(len(tab))
    e = np.sqrt(np.diag(C))
    tab["rp/rs_err_low"] = tab["rp/rs_err_hih"] = e / (2 * tab["rp/rs"])
    tab.rename(columns={tab.columns[0]: ""}).to_csv(OUT / f"{g}_NRCALONG_R100_boot.csv", index=False)
    rho = lib.corr(C)
    ev, iu = np.linalg.eigvalsh(rho), np.triu_indices(len(tab), 1)
    print(g, f"error {np.median(e) * 1e6:.1f} ppm, over quoted {np.median(e / v[f'{g}_quoted']):.2f}; r mean {rho[iu].mean():.2f} neighbour {np.diag(rho, 1).mean():.2f}; eigenvalues {ev[0]:.3f}-{ev[-1]:.1f}, condition {ev[-1] / ev[0]:.0f}")
    parts.append((tab["wave"], tab["wave_low"], tab["wave_hig"], np.full(len(tab), g), rho))
wl, lo, hi, group = (np.concatenate([p[k] for p in parts]) for k in range(4))
n = len(parts[0][0])
rho = np.zeros((len(wl),) * 2)
rho[:n, :n], rho[n:, n:] = parts[0][4], parts[1][4]
o = np.argsort(wl)
rho = 0.5 * (rho + rho.T)[np.ix_(o, o)]
np.fill_diagonal(rho, 1.0)
np.savez(OUT / "correlation.npz", correlation=rho, wl_lo=lo[o], wl_hi=hi[o], group=group[o])
