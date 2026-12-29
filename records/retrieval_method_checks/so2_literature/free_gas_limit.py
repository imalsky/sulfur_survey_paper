"""Change of ln B with free gases if every heavy gas had a lower upper limit than log10 = -0.5.

    python free_gas_limit.py

Reads the kept samples of both fits of each planet. The narrower prior adds the same term to both evidences, so ln B
changes by the log ratio of the posterior weight left under the limit.
"""

import json
from pathlib import Path

import numpy as np

RESULTS = Path(__file__).resolve().parents[3] / "data/so2_significance"
GASES = ("H2O", "CO", "CO2", "CH4", "NH3", "HCN", "H2S")
LIMITS = (-0.7, -1.0, -1.5)  # log10 of the largest amount of one gas


def weight_below(samples: Path, limit: float) -> float:
    """Return the posterior weight of the samples with every gas under ``limit``."""
    with np.load(samples) as f:
        names = [str(name) for name in f["names"]]
        weight = np.exp(f["log_w"] - f["log_w"].max())
        gases = f["points"][:, [names.index(gas) for gas in GASES]]
    return float(weight[(gases < limit).all(axis=1)].sum() / weight.sum())


for result in sorted(RESULTS.glob("*/free/result.json")):
    changes = []
    for limit in LIMITS:
        left = [weight_below(result.parent / f"{name}_SO2.npz", limit) for name in ("with", "without")]
        change = np.log(left[0] / left[1]) if min(left) > 0 else np.nan
        changes.append(f"under {limit}: {change:+.2f} (weight left {left[0]:.2f}, {left[1]:.2f})")
    print(result.parents[1].name, f"ln B {json.loads(result.read_text())['ln_b']:.2f};", "; ".join(changes))
