import sys, numpy as np, cl
from colscale import hp
V = ["HD189733b", "HD209458b", "WASP-80b", "WASP-107b", "GJ3470b", "WASP-39b"]
D = {}
for p in V:
    z = np.load(cl.X + f"depth_{p}.npz"); r = z["full"].mean(); D[p] = {k: hp(z[k], 20) / r for k in ("full", "a", "b")}; D[p]["depth"] = r; D[p]["w"] = z["wave"]
    a, b = D[p]["a"], D[p]["b"]; lag = [np.mean(np.r_[a[: len(a) - k] * b[k:], b[: len(a) - k] * a[k:]]) for k in range(6)]
    print(f"{p:10s} constant excess per column {np.sign(lag[0])*abs(lag[0])**.5*1e6*r:5.0f} ppm = {np.sign(lag[0])*abs(lag[0])**.5*100:.2f} % of the depth; correlation at lags 1-5", np.round(np.array(lag[1:]) / lag[0], 2), " error", round(np.sqrt(a.var() * b.var() / len(a) / 2) / abs(lag[0]), 2))
print("same columns, two visits: covariance over the product of the constant excesses (1 = the same pattern)")
for i, p in enumerate(V):
    for q in V[i + 1:]:
        n = min(len(D[p]["full"]), len(D[q]["full"])); a, b = D[p]["full"][:n], D[q]["full"][:n]
        s = np.sqrt(np.mean(D[p]["a"] * D[p]["b"]) * abs(np.mean(D[q]["a"] * D[q]["b"])))
        out = [np.mean(a[max(0, -k): n - max(0, k)] * b[max(0, k): n - max(0, -k)]) / s for k in range(-3, 4)]
        print(f"{p:10s} {q:10s} r {np.corrcoef(a, b)[0,1]:+.3f}; shared fraction {out[3]:+.2f} +- {np.sqrt(a.var()*b.var()/n)/s:.2f}; at column shifts -3..3", np.round(out, 2))
