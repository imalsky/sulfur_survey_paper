"""The rule's score: independent per-bin term (J) against a factor on the whole matrix (B), per detector and slope size."""
import numpy as np
from scipy.special import logsumexp
D = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/reweight/"
v = np.load(D + "versions.npz")
S, B = np.linspace(0, 60e-6, 61), np.geomspace(0.5, 2, 61)


def reml(y, C, A):
    """ln likelihood with the columns of A integrated out under flat priors (constants dropped)."""
    L = np.linalg.cholesky(C)
    u, X = np.linalg.solve(L, y), np.linalg.solve(L, A)
    Q, R = np.linalg.qr(X)
    r = u - Q @ (Q.T @ u)
    return -0.5 * r @ r - np.log(np.diag(L)).sum() - np.log(np.abs(np.diag(R))).sum()


for sl in ("low", "central", "high"):
    tot = np.zeros(2)
    for g in ("F322W2", "F444W"):
        z = np.load(D + f"resid_{g}.npz")
        A = z["A"] / np.linalg.norm(z["A"], axis=0)
        C, I = v[f"{g}_{sl}"], np.eye(len(z["y"]))
        j, b = (np.array([reml(z["y"], M, A) for M in Ms]) for Ms in ([C + s**2 * I for s in S], [C * k**2 for k in B]))
        l0 = reml(z["y"], C, A)
        sc = np.array([logsumexp(j) - np.log(len(j)), logsumexp(b) - np.log(len(b))]) - l0
        tot += sc
        pj, pb = np.exp(j - logsumexp(j)), np.exp(b - logsumexp(b))
        q = lambda x, p: np.round(np.interp((0.16, 0.5, 0.84), np.cumsum(p), x), 2)
        print(f"{sl:8s}{g}: ln score over no term: J {sc[0]:+.2f}, B {sc[1]:+.2f}; maxima J {j.max() - l0:+.2f} B {b.max() - l0:+.2f}; s = {q(S * 1e6, pj)} ppm, b = {q(B, pb)}")
    print(f"{sl:8s}sum J {tot[0]:+.2f}  B {tot[1]:+.2f}")
