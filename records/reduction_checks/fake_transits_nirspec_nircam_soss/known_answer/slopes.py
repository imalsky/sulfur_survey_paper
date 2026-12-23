"""Rms over dip places of the wavelength slope of fake dips, in its own error: independent bins, smoothed, raw and shrunk matrix (offset free). Run in the folder of dips.py's output."""
import glob
import numpy as np
kind = lambda f: "NIRCam" if "nrcalong" in f else f"SOSS order {f[-5]}" if "order" in f else "NIRSpec"
T = {}
for f in sorted(glob.glob("dips_*.npz")):
    z = np.load(f); u = z["wl"] - z["wl"].mean(); q = []
    for i, e in enumerate(z["err"]):
        for R in (np.eye(len(u)), z["smo"][i], z["raw"][i], z["shr"][i]):
            U = np.stack([np.ones(len(u)), u], 1); W = np.diag(1 / e**2); N = np.linalg.inv(U.T @ W @ U); G = N @ U.T @ W; V = G @ (R * np.outer(e, e)) @ G.T
            q.append((G @ (z["z"][i] * e))[1] / np.sqrt(V[1, 1]))
    q = np.array(q).reshape(-1, 4); r = np.sqrt((q**2).mean(0)); T.setdefault(kind(f), []).append(r); print(f"{f[5:-4]:28s}", " ".join(f"{v:5.2f}" for v in r), f" shrinkage {z['lam'].mean():.2f}")
for k, v in T.items(): print(f"{k:14s} rms over {len(v)} sets: independent, smoothed, raw, shrunk", np.sqrt((np.array(v) ** 2).mean(0)).round(2))
