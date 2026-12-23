"""Weight at extreme sulfur, and how H2-rich those columns are: python corner_h2.py NAME [NAME ...]"""
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ATOMIC = {"H": 1.008, "O": 15.999, "C": 12.011, "N": 14.007, "S": 32.06, "He": 4.0026}
net = (Path("/home/imalsky/VULCAN_Project/VULCAN-JAX/src/vulcan3/thermo") / "SNCHO_photo_network_2025.txt")
for name in sys.argv[1:]:
    run = HERE / "runs" / name
    p, r = np.load(run / "nautilus_posterior.npz"), np.load(run / "rows.npz")
    n = [str(k) for k in p["param_names"]]
    w = np.exp(p["log_w"] - p["log_w"].max())
    w /= w.sum()
    sh = (p["theta"][:, n.index("lnZ")] + p["theta"][:, n.index("s_o")]) / np.log(10) + 1.0  # solar units: baseline 10x solar
    cfg = yaml.safe_load((run / "vulcan_cfg.yaml").read_text())
    shr = (r["theta"][:, n.index("lnZ")] + r["theta"][:, n.index("s_o")]) / np.log(10) + 1.0
    Y = r["Y"]
    tot = Y.sum(-1)
    big = np.sort(Y[:, 50] / tot[:, 50][:, None], axis=1)[:, ::-1]
    print(name, "P(S/H > 100, 300, 1000, 3000 x solar) =", [f"{w[sh > np.log10(t)].sum():.4f}" for t in (100, 300, 1000, 3000)],
          "| largest species' share at the middle layer, weighted 2.5 %/median:",
          np.round([np.interp(q, np.cumsum(r["iw"][np.argsort(big[:, 0])]) / r["iw"].sum(), np.sort(big[:, 0])) for q in (0.025, 0.5)], 3),
          "| the same for rows above 300x:", np.round(np.median(big[shr > np.log10(300), 0]) if (shr > np.log10(300)).any() else np.nan, 3), int((shr > np.log10(300)).sum()), "rows")
    if name == sys.argv[1]:
        print("   config abundances:", {k: v for k, v in cfg.items() if k.endswith("_H") or "metal" in k or "abun" in k})
