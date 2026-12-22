"""Do the other F322W2 visits show HD 189733b's residual pattern? Residuals against each planet's own posterior mean."""
import numpy as np
R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_checks/runs/"
RUNS = {"HD189": "hd189733b_all_nautilus", "HD209": "hd209458b_big", "HD209p2": "hd209458b_all_nautilus_partial2", "W107": "wasp107b_all_nautilus_temper",
        "W80": "wasp80b_all_nautilus_temper", "GJ3470": "gj3470b_all_nautilus_partial", "W39": "wasp39b_all_nautilus_interim_140338"}
res = {}
for k, d in RUNS.items():
    s, r, o = (np.load(R + d + f"/{f}.npz", allow_pickle=True) for f in ("spectra", "rows", "observations"))
    if k == "HD189": print({q: r[q].shape for q in r}, {q: o[q].shape for q in o}, {q: s[q].shape for q in s})
    g = o["group"].astype(str)
    i = np.array(["F322" in x for x in g])
    if not i.any(): print(k, set(g)); continue
    w = r["iw"] if "iw" in r and len(r["iw"]) == len(s["mu"]) else np.ones(len(s["mu"])); w = w / w.sum()
    ok = np.isfinite(s["mu"]).all(1); w = w * ok; w /= w.sum()
    mu = np.nan_to_num(s["mu"])
    m = w @ mu
    lo, hi = (o[q][i] for q in ("wl_lo", "wl_hi"))
    pcs = np.linalg.svd(((mu - m) * np.sqrt(w)[:, None])[:, i], full_matrices=False)[2][:12]
    dep, sig = o["depth"][i], o["sigma"][i]
    y = dep - m[i]; W = sig ** -2; y = y - (W * y).sum() / W.sum()
    res[k] = dict(lo=np.round(lo, 5), y=y / dep.mean(), s=sig / dep.mean(), P=pcs, depth=dep.mean())
    print(f"{k:8s} rows {len(mu)} bins {i.sum()} chi2 {(y**2*W).sum():.1f}  depth {dep.mean()*1e6:.0f} ppm, sigma {np.median(sig)*1e6:.0f}, resid sd {y.std()*1e6:.0f} ppm, lag1 {np.corrcoef(y[1:],y[:-1])[0,1]:.2f}")
a = res["HD189"]
np.savez("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/excess/visits.npz", **{f"{k}_{q}": v[q] for k, v in res.items() for q in v})
print("slope of the other planet's fractional residual on HD 189's; expected 1 for a gain pattern (times", "0.6 for the noise in the template)")
for k, b in res.items():
    if k == "HD189": continue
    c, ia, ib = np.intersect1d(a["lo"], b["lo"], return_indices=True)
    x, y, s = a["y"][ia], b["y"][ib], b["s"][ib]
    for npc in (0, 12):
        A = np.vstack([np.ones(len(c)), b["P"][:npc][:, ib]]).T
        X = np.column_stack([x, A]) / s[:, None]
        cov = np.linalg.pinv(X.T @ X); be = cov @ X.T @ (y / s)
        print(f"  {k:8s} {len(c)} bins, {npc:2d} PCs: slope {be[0]:+.2f} +- {cov[0,0]**.5:.2f}; in depth units {be[0]*b['depth']/a['depth']:+.2f} +- {cov[0,0]**.5*b['depth']/a['depth']:.2f}; r {np.corrcoef(x,y)[0,1]:+.2f}")
