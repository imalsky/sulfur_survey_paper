"""What jwst's emicorr step (390 Hz) does to the five MIRI visits.

usage: emi_step.py > emi_step.log (Eureka! Python -E -s)

Two copies of each visit, both without the first group, differ only in skip_emicorr. Per 0.5 um from 5 to 10 um: the
change of a box depth (in transit against out, the first 30 min left out) with its scatter error, and the change of the
flux level times the depth, which is what the step would do through the sky left under the trace.
"""

import json
import sys
import tomllib
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

PAPER = Path(__file__).resolve().parents[3]
COPIES = PAPER / "scratch" / "miri_firstread"
TRIM_DAYS, CLIP = 1800 / 86400, 8.0

warnings.filterwarnings("ignore")
targets = tomllib.loads((PAPER / "code/reduction_pipeline/targets.toml").read_text())
np.set_printoptions(suppress=True, linewidth=200, precision=1)
for visit in ("WASP-39b", "HAT-P-12b", "WASP-80b", "WASP-107b", "HD209458b"):
    name = f"{visit}_MIRI_LRS"
    off, on = (
        xr.open_dataset(
            sorted((COPIES / c / "data/inhouse_reductions" / name / "mirimage/Stage3").rglob("*SpecData.h5"))[-1],
            engine="h5netcdf",
            decode_times=False,
        )
        for c in ("first", "both")
    )
    orbit = json.loads((PAPER / "data/inhouse_reductions" / name / "orbit.json").read_text())["detectors"]["mirimage"]
    time, k = off["time"].to_numpy(), orbit["rp"]
    t0 = orbit["t0_bmjd"] - (orbit["time_offset"] if time[0] < orbit["time_offset"] else 0)
    x = orbit["a_rs"] * (time - t0) * 2 * np.pi / targets[name]["period"]
    z = np.hypot(x, orbit["a_rs"] * np.cos(np.radians(orbit["inc"])))
    inside, outside = z < 0.98 - k, (z > 1.02 + k) & (time > time[0] + TRIM_DAYS)
    bad = off["optmask"].to_numpy().astype(bool) | on["optmask"].to_numpy().astype(bool)
    wave, rows = off["wave_1d"].to_numpy(), []
    for low in np.arange(5.0, 10.0, 0.5):
        use = (wave >= low) & (wave < low + 0.5)
        a, b = (np.nansum(np.where(bad, np.nan, d["optspec"].to_numpy())[:, use], axis=1) for d in (off, on))
        ratio = b / a
        spread = 1.4826 * np.nanmedian(abs(ratio - np.nanmedian(ratio)))
        good = abs(ratio - np.nanmedian(ratio)) < CLIP * spread
        r_in, r_out = ratio[inside & good], ratio[outside & good]
        error = (r_in.var() / r_in.size + r_out.var() / r_out.size) ** 0.5
        rows.append([(1 - k**2) * (r_out.mean() - r_in.mean()), error, (np.nanmedian(ratio) - 1) * k**2])
    change, error, level = np.array(rows).T * 1e6
    sys.stdout.write(
        f"{visit}: depth change, ppm {change}, error {error}, mean {change.mean():.1f}, rms {change.std():.1f}; "
        f"level times depth {level}\n"
    )
