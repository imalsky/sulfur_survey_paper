"""The fit's posterior under each random network from exact ln L at draws of several rounds, and the next round's draws.

The draws of a round are picked from the fit's own nested points with known probabilities q_r, so the posterior under a
network is the importance-weighted sum over all rounds with weight (prior volume) L / sum_r n_r q_r. The next draws come
from a kernel regression of the spectrum, whose ln L is lowered where the regression is uncertain.

    python scratch/rate_errors/refit2.py ROUND N_NEXT     from the vulcan-retrieval checkout, rounds 0 to ROUND solved
"""
import sys
from emul import *

rnd, n_next = int(sys.argv[1]), int(sys.argv[2])
MIN_POINTS, L_RBF, C_RBF, NOISE = 60, 3.0, 1.0, 0.5
sc_all = (post["theta"][:, names.index("s_o")] - post["theta"][:, names.index("c_o")]) / np.log(10)
fin = np.isfinite(post["log_l"]); logpv = np.where(fin, post["log_w"] - np.where(fin, post["log_l"], 0), -np.inf)
row0 = np.load(O / "rows.npy")  # nested point of each draw number
dens = [np.tile(w0, (12, 1))] + [np.load(O / f"density_round{r}.npy") for r in range(1, rnd + 1)]
keep = np.flatnonzero(fin & (post["log_l"] > np.nanmax(post["log_l"][fin]) - 120.0)); pts = W(post["theta"][keep])
shift0, sd0 = w0 @ sc_all, np.sqrt(w0 @ (sc_all - w0 @ sc_all) ** 2)
rng = np.random.default_rng(100 + rnd)
new = {k: [] for k in ("draw", "theta", "ln_f", "kind", "row")}; nd = np.zeros((12, len(w0))); est = []
for m in range(12):
    rows, L, cnt = [], [], []
    for r, (j, g) in enumerate(sets[: rnd + 1]):
        h = np.flatnonzero((j["kind"][:, 1] == m)); cnt.append(h.size)
        rows.append(j["row"][h] if "row" in j else row0[j["draw"][h]]); L.append(np.where(g["ok"][h] & np.isfinite(g["ln_l"][h]), g["ln_l"][h], -np.inf))
    rows, L = np.concatenate(rows), np.concatenate(L)
    q = sum(c * d[m][rows] for c, d in zip(cnt, dens, strict=True))
    lv = logpv[rows] + L - np.log(q); v = np.exp(lv - lv.max()); v /= v.sum()
    s_ = sc_all[rows]; mu_, sd_ = v @ s_, np.sqrt(v @ (s_ - v @ s_) ** 2); ess = 1 / (v**2).sum(); est.append((mu_ - shift0, sd_, ess))
    X, Z, _ = D[m]; C_ = coords(X, Z); T, Tp = X @ C_, pts @ C_
    K = kern(T, T, L_RBF, C_RBF, 1.0) + NOISE * np.eye(len(T)); inv = np.linalg.inv(K); alpha = inv @ Z
    lo = Z - loo(K - NOISE * np.eye(len(T)), Z, NOISE); var_loo = 1 / np.diag(inv); per = (lo ** 2).sum(1) / var_loo; kap = np.median(per)
    ll = np.empty(len(pts))
    for a in range(0, len(pts), 5000):
        k = kern(Tp[a : a + 5000], T, L_RBF, C_RBF, 1.0); pv = 1e4 + (Tp[a : a + 5000] ** 2).sum(1) + C_RBF * L_RBF**2 - ((k @ inv) * k).sum(1)
        ll[a : a + 5000] = np.asarray(LL(jnp.asarray(k @ alpha * s))) - 0.5 * kap * (pv + NOISE)
    ll[ll > post['log_l'][fin].max() + 2.0] = -np.inf  # better than any spectrum of the fit's own network: an extrapolation
    for beta in np.append(np.arange(1.0, 0.1, -0.05), 0.1):  # tempered toward the survey fit's own posterior
        lp = logpv[keep] + beta * ll + (1 - beta) * post["log_l"][keep]; p = np.exp(lp - lp.max()); p /= p.sum()
        if 1 / (p**2).sum() >= (MIN_POINTS if ess > 6 else 25): break
    e = p @ sc_all[keep]
    seen = np.array([ll[np.flatnonzero(keep == r)[0]] if r in set(keep) else np.nan for r in rows[L > L.max() - 12]])
    print(f"  network {m:2d}: S/C shift {est[-1][0]:+.3f} +- {sd_ / np.sqrt(ess):.3f}, sd {sd_:.3f}, effective draws {ess:4.1f} of {len(L)}, best ln L {L.max():.1f}; "
          f"emulated {e - shift0:+.3f}, sd {np.sqrt(p @ (sc_all[keep] - e) ** 2):.3f}, beta {beta:.2f}, points {1 / (p**2).sum():.0f}; penalised minus exact ln L at its best draws {np.nanmean(seen - L[L > L.max() - 12]):+.1f}", flush=True)
    n_m = n_next if ess < 10 else 0  # more draws only where few count so far
    if not n_m: continue
    pick = rng.choice(len(p), n_m, p=p); nd[m, keep] = p
    new["row"] += list(keep[pick]); new["theta"] += list(post["theta"][keep][pick]); new["kind"] += [(0, m)] * n_m
    new["draw"] += [int(base["draw"][k]) for k in ((pts[pick][:, None, :9] - X0[None, :, :9]) ** 2).sum(2).argmin(1)]
    new["ln_f"] += [j0["ln_f"][np.flatnonzero(j0["kind"][:, 1] == m)[0]]] * n_m
est = np.array(est)
print(f"S/C shift over the networks: mean {est[:, 0].mean():+.3f}, rms {np.sqrt((est[:, 0] ** 2).mean()):.3f}, sd {est[:, 0].std(ddof=1):.3f}; the fit's sd {sd0:.3f}")
print(len(new["row"]), "draws proposed")
np.savez(O / f"jobs_round{rnd + 1}.npz", **{k: np.array(v) for k, v in new.items()}); np.save(O / f"density_round{rnd + 1}.npy", nd)
