"""Scratch: share of prior draws inside the T window with the RT bottom at 10 bar (now) and at 100 bar (one grid)."""

import glob
import numpy as np
import yaml

G = 6.674e-8
rng = np.random.default_rng(1)
N = 200000
p_top = 1e-8
for spec in sorted(glob.glob("/home/imalsky/VULCAN_Project/vulcan-retrieval/runs/survey/*_all.yaml")):
    c = yaml.safe_load(open(spec))["config"]
    v = yaml.safe_load(open("/home/imalsky/VULCAN_Project/vulcan-retrieval/" + c["vulcan_cfg_name"]))
    g = G * float(v["Mp"]) / float(v["Rp"]) ** 2
    Tirr = rng.uniform(*c["prior_Tirr"], N)
    kap = 10 ** rng.uniform(*c["prior_log10kappa"], N)
    gam = 10 ** rng.uniform(*c["prior_log10gamma"], N)
    Tint = rng.uniform(*c["prior_Tint"], N)

    def T(p):
        """Return the Guillot temperature (K) of every prior draw at the pressures p (bar)."""
        tau = p[None] * 1e6 * kap[:, None] / g
        fac = 2 / 3 + 3**-0.5 * (
            1 / gam[:, None] + (gam[:, None] - 1 / gam[:, None]) * np.exp(-gam[:, None] * tau * 3**0.5)
        )
        return (0.75 * Tint[:, None] ** 4 * (2 / 3 + tau) + 0.75 * Tirr[:, None] ** 4 * 0.25 * fac) ** 0.25

    art10 = T(np.logspace(np.log10(p_top), 1, 100))
    deep = T(np.logspace(1, 2, 11))
    art100 = T(np.logspace(np.log10(p_top), 2, 100))
    now = (art10.min(1) >= 220) & (art10.max(1) <= 2980) & (deep.max(1) <= 6000)
    one = (art100.min(1) >= 220) & (art100.max(1) <= 2980)
    lost = now & np.logical_not(one)
    hot = Tint[lost]
    print(
        f"{spec.split('/')[-1][:-9]:10s} g {g:7.0f}  in window now {now.mean():.2f}  one grid {one.mean():.2f}  "
        f"lost {lost.sum() / max(1, now.sum()):.2f} of kept; "
        f"their Tint median {np.median(hot) if hot.size else 0:.0f} K, "
        f"log10 kappa median {np.median(np.log10(kap[lost])) if hot.size else 0:.1f}"
    )
