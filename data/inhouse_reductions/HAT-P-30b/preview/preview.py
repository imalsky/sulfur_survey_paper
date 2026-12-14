"""Preview: the HAT-P-30b channels fitted so far against the published BOWIE-ALIGN Eureka! R100 spectrum.

Each detector's weighted-mean offset is removed, as in the pass test. Writes preview.png beside this script.
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/imalsky/.claude/skills/scientific-plotting")
from sciplot import INK, MS, RED, legend, square  # noqa: E402

TOP = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b")
PUB = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_data/raw/zenodo_23244472/transmission_spectra/HAT-P-30b_Eureka_R100_{}.txt"
PPM = 1e6
fig, ax = square()
span = []
for k, det in enumerate(("nrs1", "nrs2")):
    mid, width, pub, pub_err = np.loadtxt(PUB.format(det), unpack=True)
    span += [mid[0] - width[0] / 2, mid[-1] + width[-1] / 2]
    files = sorted(glob.glob(str(TOP / det / "Stage5" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")))
    idx = np.array([int(f[-6:-4]) for f in files])
    t = [pd.read_csv(f).set_index("Parameter") for f in files]
    rp = np.array([x.loc["rp", "50th"] for x in t])
    rp_err = np.array([0.5 * (x.loc["rp", "84th"] - x.loc["rp", "16th"]) for x in t])
    d, de = rp**2, 2 * rp * rp_err
    w = 1 / pub_err[idx] ** 2
    off = np.sum(w * (d - pub[idx])) / np.sum(w)
    r = (d - off - pub[idx]) / pub_err[idx]
    print(f"{det}: {len(idx)}/{len(mid)} channels, offset {off * PPM:+.0f} ppm, rms {np.sqrt(np.mean(r**2)):.2f} sigma, "
          f"beyond 2 sigma {np.mean(np.abs(r) > 2):.0%}, error ratio ours/published {np.median(de / pub_err[idx]):.2f}")
    ax.errorbar(mid, pub * PPM, pub_err * PPM, fmt="o", color=INK, ms=MS, elinewidth=0.8, capsize=0,
                label="published (Claringbold et al.)" if k == 0 else None)
    ax.errorbar(mid[idx], (d - off) * PPM, de * PPM, fmt="s", color=RED, ms=MS, elinewidth=0.8, capsize=0,
                label="this work, offset removed" if k == 0 else None)
ax.set_xlim(min(span), max(span))  # the bins' outer edges
ax.set_xlabel(r"wavelength ($\mu$m)")
ax.set_ylabel("transit depth (ppm)")
legend(ax)
fig.savefig(Path(__file__).with_name("preview.png"), dpi=300)
