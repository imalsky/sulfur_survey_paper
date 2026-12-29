"""Changed-rate solves for perturb.py: random networks on many draws, and single reactions on a few.

    python scratch/rate_errors/jobs.py CASE COLUMNS OUT     writes OUT_single.npz and OUT_network.npz; from the vulcan-retrieval checkout
"""

import pickle
import sys
from pathlib import Path

import numpy as np
from analyse import SIGMA_PHOTO, SIGMA_THERMAL
from net import reactions

NEAR = 0.01  # adjoint.py's
N_NETWORK, N_DRAW, N_SINGLE = 12, 40, 6  # networks, draws solved on each, draws for the single reactions
STEP = 0.1  # ln k step of the single-reaction differences
SINGLE = ["S2 -> S + S", "SH -> H + S", "SO -> S + O", "OH + S -> H + SO", "OH + CO -> H + CO2", "H + S2 + M -> HS2 + M",
          "SO + SO -> SO2 + S", "H + H + M -> H2 + M"]  # fmt: skip

case, columns, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
net, pairs = reactions()
good = [int(p.stem[-3:]) for p in sorted(columns.glob(f"{case}_???.pkl")) if pickle.loads(p.read_bytes())["final"].longdy < NEAR]
sig = np.array([SIGMA_PHOTO if p else SIGMA_THERMAL for _, _, p in pairs])
eps = np.random.default_rng(2).normal(size=(N_NETWORK, len(pairs))) * sig  # ln k change per reaction


def rows(change):
    f = np.zeros(net.nr + 1)
    for (_, r, _), c in zip(pairs, change, strict=True):
        f[r] = c
    return f


draw, ln_f, kind = [], [], []
for j, name in enumerate(SINGLE):
    hit = [k for k, (label, _, _) in enumerate(pairs) if label.strip() == name]
    if len(hit) != 1:
        raise ValueError(f"{name}: {len(hit)} reactions of that name")
    for step in (STEP, -STEP):
        for i in good[:N_SINGLE]:
            draw.append(i), ln_f.append(rows(step * (np.arange(len(pairs)) == hit[0]))), kind.append((1, hit[0]))
for m, e in enumerate(eps):
    for i in good[:N_DRAW]:
        draw.append(i), ln_f.append(rows(e)), kind.append((0, m))
kind = np.array(kind)
for name, pick in (("network", kind[:, 0] == 0), ("single", kind[:, 0] == 1)):
    np.savez(f"{out}_{name}.npz", draw=np.array(draw)[pick], ln_f=np.array(ln_f)[pick], kind=kind[pick], eps=eps)
print(f"{len(draw)} solves on {len(good)} usable columns")
