"""Size of the 1/f step's change on the real WASP-39b spectrum, per science bin, from a synth_1f.py run on real_table.py.

usage: real_size.py F_DIR NPZ NONE_NPZ LEVEL SPEC_ORDER1_CSV SPEC_ORDER2_CSV

Per column the change is dhat(method) - dhat(none) of the real departure table, over AMP (from the npz); per bin it is the flux-weighted
mean over the bin's columns (wave_low <= wave < wave_hig), against the bin error of the spectrum.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import banded, recovered

fdir, path, level = Path(sys.argv[1]), sys.argv[2], sys.argv[4]
z, zn = np.load(path), np.load(sys.argv[3])
amp = float(z["amp"])
for k, spec_csv in (("order1", sys.argv[5]), ("order2", sys.argv[6])):
    f = banded(np.load(fdir / f"f_{k}.npz"), k)
    d, de, w = recovered(
        z[f"orig_{level}_{k}"],
        z[f"syn_{level}_{k}"],
        f["columns"],
        amp * f["delta_depth"],
        1 + amp * (f["f"] - 1),
        keep_all=True,
    )
    dn, _, _ = recovered(
        zn[f"orig_both_{k}"],
        zn[f"syn_both_{k}"],
        f["columns"],
        amp * f["delta_depth"],
        1 + amp * (f["f"] - 1),
        keep_all=True,
    )
    change = (d - dn) / amp * 1e6  # ppm per column: what the 1/f step adds
    s = pd.read_csv(spec_csv)
    sig = (2 * s["rp/rs"] * 0.5 * (s["rp/rs_err_low"] + s["rp/rs_err_hih"])).to_numpy() * 1e6
    rows = []
    for lo, hi, e in zip(s["wave_low"], s["wave_hig"], sig, strict=True):
        m = (f["wave"] >= lo) & (f["wave"] < hi) & np.isfinite(change) & (w > 0)
        rows.append((lo, hi, np.sum(w[m] * change[m]) / np.sum(w[m]) if m.any() else np.nan, e))
    t = pd.DataFrame(rows, columns=["wave_low", "wave_hig", "change_ppm", "bin_error_ppm"])
    t["z"] = t.change_ppm / t.bin_error_ppm
    c = t.change_ppm - t.change_ppm.median()
    print(
        f"{k}: {t.change_ppm.notna().sum()} bins; change {t.change_ppm.min():+.1f} to {t.change_ppm.max():+.1f} ppm "
        f"(median {t.change_ppm.median():+.1f}); about the median: largest {np.abs(c).max():.1f} ppm, rms "
        f"{np.sqrt(np.nanmean(c**2)):.1f} ppm; in bin errors largest {np.nanmax(np.abs(c / t.bin_error_ppm)):.3f}, "
        f"rms {np.sqrt(np.nanmean((c / t.bin_error_ppm) ** 2)):.3f}"
    )
    t.to_csv(Path(path).with_name(f"real_size_{k}_{level}.csv"), index=False, float_format="%.3f")
