"""Smooth each residual correlation matrix: R_ij = a + b exp(-|i-j|/L) off the diagonal (least squares, a, b >= 0), so its sampling noise does not enter; and its slope test."""
import glob, os, numpy as np
from scipy.optimize import nnls
os.makedirs("hms", exist_ok=True)
for f in sorted(glob.glob("hm/*.npz")):
    z = np.load(f); C = z["C"]; wl = z["wl"]; n = len(wl); I, J = np.triu_indices(n, 1); y = C[I, J]; ok = np.isfinite(y); d = np.abs(I - J)
    best = min(((nnls(np.stack([np.ones(ok.sum()), np.exp(-d[ok] / L)], 1), y[ok]), L) for L in (1, 2, 4, 8, 16, 32)), key=lambda v: v[0][1])
    (a, b), L = best[0][0], best[1]; R = a + b * np.exp(-np.abs(np.subtract.outer(np.arange(n), np.arange(n))) / L); R[np.arange(n), np.arange(n)] = 1
    nm = os.path.basename(f)[:-4]; np.savez(f"hms/{nm}.npz", C=R, wl=wl)
    t = np.load(f"out/tilt_{nm}.npz"); u = (wl - wl.min()) / np.ptp(wl) - .5; r = []
    for amp, e in zip(t["amp"], t["err"]):
        q = []
        for g in (1, 2):
            U = np.stack([u**k for k in range(g + 1)], 1); W = 1 / e**2; N = np.linalg.inv(U.T @ (U * W[:, None])); G = N @ (U * W[:, None]).T; V = G @ (R * np.outer(e, e)) @ G.T; q += [(G @ amp)[g] / np.sqrt(V[g, g]), np.sqrt(V[g, g] / N[g, g])]
        r.append(q)
    r = np.array(r); print(f"{nm:30s} bins {n:3d} nan {np.isnan(C).sum():5d} min eig {np.linalg.eigvalsh(np.nan_to_num(C)).min():+.3f} | shared {a:.3f}, local {b:.3f} over {L} bins | slope error x{r[:,1].mean():.2f} | fake slope rms {np.sqrt((t['sl']**2).mean()):.2f} -> {np.sqrt((r[:,0]**2).mean()):.2f}, curve {np.sqrt((t['cu']**2).mean()):.2f} -> {np.sqrt((r[:,2]**2).mean()):.2f}")
