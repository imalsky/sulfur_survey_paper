"""Collect the Stage 5 spectra of one test and compare them with the published spectrum and the original run.

usage: collect.py TESTDIR OUT_JSON [OTHER_TESTDIR ...]
Reads TESTDIR/DET/{white,chunk*}/S5_*/ap4_bg*/S5_emcee_fitparams_*.csv. Arithmetic as driver/compare.py:
depth = rp^2 (rp = 50th percentile), depth error = 2 rp (84th-16th)/2, weighted mean offset (weights 1/published
error^2) removed per detector, residuals in published sigma. Also reports the depth change against the original
run (HAT-P-30b/) in ppm and in units of the original run's error, and any scatter_mult values. Extra TESTDIRs give
the change against those runs too (for the sampler-noise comparison).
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
ORIG = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/{det}/Stage5/S5_*/ap4_bg*"
PPM = 1e6


def read_channels(pattern_dirs: list[str], nch: int) -> dict:
    """Return rp, rp_err, scatter arrays ordered by channel index."""
    rp, err, sc = np.full(nch, np.nan), np.full(nch, np.nan), np.full(nch, np.nan)
    for d in pattern_dirs:
        for f in glob.glob(f"{d}/S5_emcee_fitparams_ch*.csv"):
            i = int(re.search(r"_ch(\d+)\.csv", f).group(1))
            t = pd.read_csv(f).set_index("Parameter")
            rp[i] = t.loc["rp", "50th"]
            err[i] = 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"])
            if "scatter_mult" in t.index:
                sc[i] = t.loc["scatter_mult", "50th"]
    return {"rp": rp, "rp_err": err, "scatter_mult": sc}


def run_dirs(testdir: str, det: str) -> list[str]:
    """Return the sorted Stage 5 result folders of one detector in a test folder."""
    return sorted(glob.glob(f"{testdir}/{det}/chunk*/S5_*/ap4_bg*"))


def main() -> None:
    """Collect the spectra of the test folder given on the command line and write the JSON comparison."""
    testdir, out_json, others = sys.argv[1], sys.argv[2], sys.argv[3:]
    out = {"testdir": testdir}
    for det in ("nrs1", "nrs2"):
        mid, width, pub, pub_err = np.loadtxt(PUB.format(det=det), unpack=True)
        n = len(mid)
        new = read_channels(run_dirs(testdir, det), n)
        if np.isnan(new["rp"]).any():
            out[det] = {"error": f"{int(np.isnan(new['rp']).sum())} of {n} channels missing"}
            continue
        depth, depth_err = new["rp"] ** 2, 2 * new["rp"] * new["rp_err"]
        w = 1 / pub_err**2
        offset = np.sum(w * (depth - pub)) / np.sum(w)
        resid = (depth - offset - pub) / pub_err
        o = read_channels(glob.glob(ORIG.format(det=det)), n)
        o_depth, o_err = o["rp"] ** 2, 2 * o["rp"] * o["rp_err"]
        d = {
            "n_bins": n,
            "mean_offset_ppm": offset * PPM,
            "rms_sigma": float(np.sqrt(np.mean(resid**2))),
            "fraction_beyond_2sigma": float(np.mean(np.abs(resid) > 2)),
            "median_error_ratio_over_published": float(np.median(depth_err / pub_err)),
            "median_error_ppm": float(np.median(depth_err) * PPM),
            "change_vs_original_ppm_rms": float(np.sqrt(np.mean(((depth - o_depth) * PPM) ** 2))),
            "change_vs_original_sigma_rms": float(np.sqrt(np.mean(((depth - o_depth) / o_err) ** 2))),
            "change_vs_original_mean_ppm": float(np.mean((depth - o_depth) * PPM)),
            "scatter_mult_median": None
            if np.isnan(new["scatter_mult"]).all()
            else float(np.nanmedian(new["scatter_mult"])),
            "bins": {
                "wave_um": mid.tolist(),
                "depth": depth.tolist(),
                "depth_err": depth_err.tolist(),
                "resid_vs_published_sigma": resid.tolist(),
                "change_vs_original_ppm": ((depth - o_depth) * PPM).tolist(),
                "change_vs_original_sigma_orig_err": ((depth - o_depth) / o_err).tolist(),
                "change_vs_original_sigma_own_err": ((depth - o_depth) / depth_err).tolist(),
                "scatter_mult": new["scatter_mult"].tolist(),
            },
        }
        for other in others:
            x = read_channels(run_dirs(other, det), n)
            if not np.isnan(x["rp"]).any():
                xd = x["rp"] ** 2
                d[f"change_vs_{Path(other).name}_ppm_rms"] = float(np.sqrt(np.mean(((depth - xd) * PPM) ** 2)))
        out[det] = d
    Path(out_json).write_text(json.dumps(out, indent=1))
    for det in ("nrs1", "nrs2"):
        print(det, {k: v for k, v in out[det].items() if k != "bins"})


if __name__ == "__main__":
    main()
