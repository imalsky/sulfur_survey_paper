"""Shift of the fit's abundance ratios under the 12 random networks, from the exact ln L of every round's draws.

python scratch/rate_errors/final.py COLUMNS     from the vulcan-retrieval checkout

Superseded by the four-planet test in extensive_methods.md, "Uncertain reaction rates": two of the 12 networks had too few good draws here.
"""

import sys

import numpy as np

O = sys.argv[1] + "/"
p = np.load("output/survey/wasp39b_all_nautilus/nautilus_posterior.npz")
names, theta, fin = [str(x) for x in p["param_names"]], p["theta"], np.isfinite(p["log_l"])
w = np.where(fin, np.exp(p["log_w"] - p["log_w"][fin].max()), 0.0)
w /= w.sum()
first = np.load(O + "jobs_round1_used.npz")
d1 = np.load(O + "density_round1.npy")
for m in range(12):  # the density of round 1 was computed again after its draws were picked: it must be the same one
    h = first["kind"][:, 1] == m
    e = np.log(d1[m][first["row"][h]]) - p["log_w"][first["row"][h]] - first["delta"][h]
    if np.ptp(e) > 1e-3:
        raise RuntimeError(f"network {m}: the density of round 1 is not the one its draws came from")
col = {n: theta[:, k] for k, n in enumerate(names)}
ratios = {
    "S/C": col["s_o"] - col["c_o"], "S/O": col["s_o"], "C/O": col["c_o"], "S/H": col["lnZ"] + col["s_o"], "O/H": col["lnZ"],
}  # fmt: skip
rows = np.load(O + "rows.npy")
jobs = [np.load(O + "jobs_network.npz"), first] + [np.load(O + f"jobs_round{r}.npz") for r in (2, 3)]
got = [np.load(O + "changed_network.npz")] + [np.load(O + f"changed_round{r}.npz") for r in (1, 2, 3)]
dens = [np.tile(w, (12, 1)), d1] + [np.load(O + f"density_round{r}.npy") for r in (2, 3)]
picked = []
for m in range(12):
    at, ln_l, count = [], [], []
    for j, g in zip(jobs, got, strict=True):
        h = np.flatnonzero(j["kind"][:, 1] == m)
        count.append(len(h))
        at.append(j["row"][h] if "row" in j else rows[j["draw"][h]])
        ln_l.append(np.where(g["ok"][h], g["ln_l"][h], -np.inf))
    at, ln_l = np.concatenate(at), np.concatenate(ln_l)
    lv = p["log_w"][at] - p["log_l"][at] + ln_l - np.log(sum(c * d[m][at] for c, d in zip(count, dens, strict=True)))
    v = np.exp(lv - lv.max())
    picked.append((at, v / v.sum()))
rng = np.random.default_rng(0)
for name, q in ratios.items():
    s = q / np.log(10)
    s0 = w @ s
    sd = np.sqrt(w @ (s - s0) ** 2)
    shift = np.array([v @ s[at] - s0 for at, v in picked])
    err = np.array([np.sqrt(v**2 @ (s[at] - v @ s[at]) ** 2) for at, v in picked])
    width = np.array([np.sqrt(v @ (s[at] - v @ s[at]) ** 2) for at, v in picked])
    pick = rng.integers(12, size=(4000, 12))
    boot = np.sqrt(np.maximum((shift[pick] ** 2 - err[pick] ** 2).mean(1), 0.0))
    print(
        f"{name}: fit sd {sd:.3f}; shifts mean {shift.mean():+.3f}, rms {np.sqrt((shift**2).mean()):.3f}, less sampling noise "
        f"{np.sqrt((shift**2 - err**2).mean()):.3f} (16-84 % over networks {np.percentile(boot, 16):.3f}-{np.percentile(boot, 84):.3f}), "
        f"median size {np.median(np.abs(shift)):.3f}; sd of all networks' posteriors together {np.sqrt((width**2).mean() + shift.var()):.3f}\n"
        f"    shifts {np.round(shift, 2)}\n    errors {np.round(err, 2)}"
    )  # fmt: skip

# How well each network can fit the data at all: its evidence against the fit's own network, and the shift it gives as a weight.
ln_z = []
for m in range(12):
    at, ln_l, count = [], [], []
    for j, g in zip(jobs, got, strict=True):
        h = np.flatnonzero(j["kind"][:, 1] == m)
        count.append(len(h))
        at.append(j["row"][h] if "row" in j else rows[j["draw"][h]])
        ln_l.append(np.where(g["ok"][h], g["ln_l"][h], -np.inf))
    at, ln_l = np.concatenate(at), np.concatenate(ln_l)
    ln_z.append(np.log(np.sum(w[at] * np.exp(ln_l - p["log_l"][at]) / sum(c * d[m][at] for c, d in zip(count, dens, strict=True)))))
ln_z = np.array(ln_z)
s = ratios["S/C"] / np.log(10)
shift = np.array([v @ s[at] - w @ s for at, v in picked])
u = np.exp(ln_z - ln_z.max())
u /= u.sum()
print("ln evidence against the fit's network", np.round(ln_z, 1))
print(f"S/C shifts weighted by it: mean {u @ shift:+.3f}, rms {np.sqrt(u @ shift**2):.3f}, effective networks {1 / (u**2).sum():.1f}")
