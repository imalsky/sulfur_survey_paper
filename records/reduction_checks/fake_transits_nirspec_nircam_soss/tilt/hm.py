"""Slope error from the published residual covariance (Holmberg & Madhusudhan 2023, eq. 11-12) against the slopes of the fake dips."""
src = open("cause.py").read(); i = src.index("dtm = np.median"); exec(compile(src[:i], "cause", "exec"))
f = np.load(f"out/tilt_{name}_{det}.npz")
E = np.nan_to_num(Rz); cnt = np.isfinite(Rz).astype(float); S = (E @ E.T) / (cnt @ cnt.T); sd = np.sqrt(np.diag(S)); C = S / np.outer(sd, sd)
uu = (wl - wl.min()) / np.ptp(wl) - .5
def slope_ratio(C, e, deg, a):
    """Slope (or curve) error with correlation C over the error for independent bins; and the generalised-least-squares score of dips a."""
    U = np.stack([uu**j for j in range(deg + 1)], 1); W = 1 / e**2; N = np.linalg.inv(U.T @ (U * W[:, None])); G = N @ (U * W[:, None]).T
    V = G @ (C * np.outer(e, e)) @ G.T; return (G @ a)[deg] / np.sqrt(V[deg, deg]), np.sqrt(V[deg, deg] / N[deg, deg])
r = [[slope_ratio(C, f["err"][k], g, f["amp"][k]) for g in (1, 2)] for k in range(len(f["places"]))]
q = lambda g: np.sqrt(np.mean([v[g][0] ** 2 for v in r]))
off = C[np.triu_indices(nb, 1)]
print(f"HM {name} {det} | mean correlation {off.mean():+.3f}, neighbours {np.diag(C, 1).mean():+.3f} | slope error x{np.mean([v[0][1] for v in r]):.2f}, curve x{np.mean([v[1][1] for v in r]):.2f} | fake-dip slope rms {np.sqrt((f['sl']**2).mean()):.2f} -> {q(0):.2f}, curve {np.sqrt((f['cu']**2).mean()):.2f} -> {q(1):.2f}")
np.savez(f"hm/{name}_{det}.npz", C=C, wl=wl)
