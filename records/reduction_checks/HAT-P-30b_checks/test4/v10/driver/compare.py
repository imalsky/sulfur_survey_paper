"""Compare our Stage 5 spectra with a published spectrum, bin for bin.

usage: compare.py TARGET
Writes TARGET/compare.json and TARGET/compare.png. Pass test (fixed in advance): after removing each
detector's weighted-mean depth offset, rms of (ours - published)/published_error < 1.0 and fewer than
10 % of bins beyond 2 sigma, in each detector.
"""

import glob
import json
import os
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.expanduser("~/.claude/skills/scientific-plotting"))
from sciplot import CYC, INK, MS, legend, panels  # noqa: E402

DRIVER = Path(__file__).resolve().parent
PPM = 1e6
RMS_LIMIT = 1.0
FRACTION_2SIGMA_LIMIT = 0.10
BIN_CENTRE_TOL_UM = 1e-4
DAY_OFFSET = 2400000.5  # BJD - BMJD


def main() -> None:
    """Compare the target given on the command line with its published spectrum and write the JSON and figure."""
    target = sys.argv[1]
    with open(DRIVER / "targets.toml", "rb") as f:
        table = tomllib.load(f)[target]
    topdir = DRIVER.parent / target
    out = {
        "target": target,
        "criterion": f"rms<{RMS_LIMIT}, fraction beyond 2 sigma<{FRACTION_2SIGMA_LIMIT}, per detector",
    }
    fig, axes = panels(2, 2)
    passed = True
    for col, det in enumerate(sorted(k for k, v in table.items() if isinstance(v, dict))):
        d = table[det]
        mid, width, pub, pub_err = np.loadtxt(d["bins_file"], unpack=True)
        files = sorted(glob.glob(str(topdir / det / "Stage5" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")))
        if len(files) != len(mid):
            raise ValueError(f"{det}: {len(files)} fitted channels, {len(mid)} published bins")
        ours_mid = np.loadtxt(topdir / det / "bins.txt").mean(axis=1)
        if np.abs(ours_mid - mid).max() > BIN_CENTRE_TOL_UM:
            raise ValueError(f"{det}: our bin centres differ from the published ones")
        rp, rp_err = [], []
        for f in files:
            t = pd.read_csv(f).set_index("Parameter")
            rp.append(t.loc["rp", "50th"])
            rp_err.append(0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"]))
        rp, rp_err = np.array(rp), np.array(rp_err)
        depth, depth_err = rp**2, 2 * rp * rp_err
        w = 1.0 / pub_err**2
        offset = np.sum(w * (depth - pub)) / np.sum(w)
        resid = (depth - offset - pub) / pub_err
        rms = float(np.sqrt(np.mean(resid**2)))
        frac2 = float(np.mean(np.abs(resid) > 2))
        ok = rms < RMS_LIMIT and frac2 < FRACTION_2SIGMA_LIMIT
        passed &= ok
        white = pd.read_csv(
            glob.glob(str(topdir / det / "Stage5" / "S5_*" / "*" / "S5_emcee_fitparams_white.csv"))[-1]
        ).set_index("Parameter")
        ours_white = {
            "t0_bjd": float(white.loc["t0", "50th"])
            + float(json.loads((topdir / det / "obs_window.json").read_text())["time_offset"])
            + DAY_OFFSET,
            "rp_rs": float(white.loc["rp", "50th"]),
            "a_rs": float(white.loc["a", "50th"]),
            "inc": float(white.loc["inc", "50th"]),
        }
        out[det] = {
            "n_bins": len(mid),
            "mean_offset_ppm": offset * PPM,
            "rms_sigma": rms,
            "fraction_beyond_2sigma": frac2,
            "pass": bool(ok),
            "median_published_error_ppm": float(np.median(pub_err) * PPM),
            "median_our_error_ppm": float(np.median(depth_err) * PPM),
            "median_error_ratio_ours_over_published": float(np.median(depth_err / pub_err)),
            "white_light_ours": ours_white,
            "white_light_paper": d.get("paper_white"),
            "bins": [
                {
                    "wave_um": float(m),
                    "published": float(p),
                    "published_err": float(e),
                    "ours": float(o),
                    "ours_err": float(oe),
                    "resid_sigma": float(r),
                }
                for m, p, e, o, oe, r in zip(mid, pub, pub_err, depth, depth_err, resid)
            ],
        }
        ax = axes[0, col]
        ax.errorbar(
            mid, pub * PPM, pub_err * PPM, fmt="o", color=INK, ms=MS, elinewidth=0.8, capsize=0, label="published"
        )
        ax.errorbar(
            mid,
            (depth - offset) * PPM,
            depth_err * PPM,
            fmt="s",
            color=CYC[0],
            ms=MS,
            elinewidth=0.8,
            capsize=0,
            label=f"this work (offset {offset * PPM:+.0f} ppm removed)",
        )
        ax.set_xlabel(r"wavelength ($\mu$m)")
        ax.set_ylabel("transit depth (ppm)")
        legend(ax)
        ax = axes[1, col]
        ax.plot(mid, resid, "o", color=CYC[0], ms=MS)
        ax.axhline(0, color=INK, lw=0.8)
        ax.set_xlabel(r"wavelength ($\mu$m)")
        ax.set_ylabel(r"residual ($\sigma$)")
    out["pass_all"] = bool(passed)
    (topdir / "compare.json").write_text(json.dumps(out, indent=1))
    fig.savefig(topdir / "compare.png", dpi=300)
    for det in sorted(k for k in out if k.startswith("nrs")):
        o = out[det]
        print(det, {k: o[k] for k in ("n_bins", "mean_offset_ppm", "rms_sigma", "fraction_beyond_2sigma", "pass")})
    print("PASS" if passed else "FAIL")


if __name__ == "__main__":
    main()
