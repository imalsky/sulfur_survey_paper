"""Depth offset of each Stage 5 variant against the published spectrum, per detector.

usage: offsets.py OUT_JSON VARIANT_DIR [VARIANT_DIR ...]
Each VARIANT_DIR holds DET/S5_*/ap4_bg*/S5_{lsq,emcee}_fitparams_chNN.csv. Depth = rp^2 (lsq: best fit; emcee: 50th
percentile). Offset = weighted mean of (ours - published), weights 1/published error^2, as compare.py; also the
plain mean, the linear slope of the difference with wavelength, and the rms of the residual after the offset.
The first VARIANT_DIR is the reference: the change of each bin against it is reported too.
"""

import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PUB = (
    "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_data/raw/zenodo_23244472/transmission_spectra/"
    "HAT-P-30b_Eureka_R100_{det}.txt"
)
PPM = 1e6


def depths(vdir: str, det: str, n: int) -> np.ndarray:
    """Return the transit depth rp^2 of each of the n channels of one variant and detector."""
    rp = np.full(n, np.nan)
    for f in glob.glob(f"{vdir}/{det}/S5_*/ap4_bg*/S5_*_fitparams_ch*.csv"):
        i = int(re.search(r"_ch(\d+)\.csv", f).group(1))
        t = pd.read_csv(f).set_index("Parameter")
        rp[i] = t.loc["rp", "50th"] if "50th" in t.columns else t.loc["rp", "Mean"]
    if np.isnan(rp).any():
        raise ValueError(f"{vdir} {det}: channels missing {np.where(np.isnan(rp))[0].tolist()}")
    return rp**2


def main() -> None:
    """Write the offset statistics of the variant folders given on the command line to JSON and print a table."""
    out_json, vdirs = sys.argv[1], sys.argv[2:]
    out = {}
    for det in ("nrs1", "nrs2"):
        mid, _, pub, pub_err = np.loadtxt(PUB.format(det=det), unpack=True)
        w = 1 / pub_err**2
        ref = depths(vdirs[0], det, len(mid))
        for v in vdirs:
            d = depths(v, det, len(mid))
            diff = d - pub
            off = np.sum(w * diff) / np.sum(w)
            res = (diff - off) / pub_err
            out.setdefault(Path(v).name, {})[det] = {
                "offset_weighted_ppm": float(off * PPM),
                "offset_mean_ppm": float(np.mean(diff) * PPM),
                "slope_ppm_per_um": float(np.polyfit(mid, diff, 1, w=np.sqrt(w))[0] * PPM),
                "resid_rms_sigma": float(np.sqrt(np.mean(res**2))),
                "change_vs_ref_mean_ppm": float(np.mean(d - ref) * PPM),
                "change_vs_ref_rms_ppm": float(np.std(d - ref) * PPM),
                "depth_ppm": (d * PPM).tolist(),
            }
    Path(out_json).write_text(json.dumps(out, indent=1))
    print(
        f"{'variant':28s} {'det':5s} {'offset_w':>9s} {'offset_m':>9s} {'slope':>8s} "
        f"{'rms_sig':>8s} {'d_vs_ref':>9s} {'sd_vs_ref':>9s}"
    )
    for v, dd in out.items():
        for det, x in dd.items():
            print(
                f"{v:28s} {det:5s} {x['offset_weighted_ppm']:9.1f} {x['offset_mean_ppm']:9.1f} "
                f"{x['slope_ppm_per_um']:8.1f}"
                f" {x['resid_rms_sigma']:8.3f} {x['change_vs_ref_mean_ppm']:9.1f} {x['change_vs_ref_rms_ppm']:9.1f}"
            )


if __name__ == "__main__":
    main()
