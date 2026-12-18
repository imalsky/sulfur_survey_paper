"""Step 6: wavelength solution. Stage 4 reruns on our columns re-mapped to Zhang's SPARTA 2024 map, the old SPARTA
2023 map (pre-September-2023 calibration, a what-if), and a uniform +3 nm shift; baseline LSQ fit; change from the
baseline bins.

usage: s6_wave.py WORK_DIR   (the folder s4run.py wrote into)
"""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib import Fitter, bar_slope, fixed_slope, load  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "logs")
base = pd.read_csv(f"{OUT}/s1_baseline.csv")
wave, sig, d0 = base.wave.to_numpy(), base.sigma_bar.to_numpy(), base.d_lsq.to_numpy()
res = {"wave": wave}
for name in ("base", "sparta2024", "sparta2023", "plus3nm"):
    lc = load(glob.glob(f"{sys.argv[1]}/{name}/nrcalong/Stage4/*/*/*LCData.h5")[0])
    d = []
    for i in range(len(wave)):
        v = Fitter(lc["t"], lc["flux"][i], lc["err"][i], lc["ld_quad"][i]).fit()
        d.append(v["rp"] ** 2 * 1e6)
    d = np.array(d)
    res[name] = d
    s = bar_slope(wave, d, base.e_emcee.to_numpy(), base.d_pub.to_numpy(), base.e_pub.to_numpy())
    print(
        f"{name:12s} delta mean {np.mean(d - d0):+7.1f}, largest |delta| {np.max(np.abs(d - d0)):6.1f} ppm, "
        f"delta slope "
        f"{fixed_slope(wave, d - d0, sig):+7.2f} ppm/um; bar slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = "
        f"{s['n_sigma']:.2f}",
        flush=True,
    )
pd.DataFrame(res).to_csv(f"{OUT}/s6_wave.csv", index=False)
