"""Bin the finer published-bin fits of a visit down to its R = 100 bins and compare with the direct R = 100 fits.

Both sets of fits come from the same Stage 3 spectra, so their difference is far smaller than a bin error
unless the bin width itself changes the fitted depth. A fine bin that straddles an R = 100 edge is shared by
its overlap fraction. The weight of a fine bin is that fraction over its depth variance (the flux, for photon
noise), and the binned error is that of the summed weights.

Usage: bin_down.py PLANET DET   (the planet folder in data/inhouse_reductions, and nrs1 or nrs2)
"""

import glob
import pathlib
import re
import sys

import numpy as np
import pandas as pd

REDUCTIONS = pathlib.Path(__file__).resolve().parents[3] / "data/inhouse_reductions"
MIN_COVER = 0.999  # an R = 100 bin is compared only when the fine bins cover this fraction of its width


def fits(top: pathlib.Path, variant: str) -> pd.DataFrame:
    """Depth and its error (both as fractions) of each channel of one Stage 5 variant, with the bin edges."""
    edges = np.loadtxt(top / f"bins_{variant}.txt")
    rows = []
    for f in glob.glob(str(top / f"Stage5_{variant}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")):
        found = re.search(r"_ch(\d+)\.csv$", f)
        if found is None:
            raise ValueError(f"no channel number in {f}")
        t = pd.read_csv(f).set_index("Parameter")
        rp = t.loc["rp", "50th"]
        err = 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"])
        rows.append({"ch": int(found.group(1)), "depth": rp**2, "err": 2 * rp * err})
    out = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    if len(out) != len(edges) or list(out["ch"]) != list(range(len(edges))):
        raise ValueError(f"{top} {variant}: {len(out)} fitted channels for {len(edges)} bins")
    out["lo"], out["hi"] = edges[:, 0], edges[:, 1]
    return out


def main() -> None:
    """Print the comparison for one detector of one visit."""
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    top = REDUCTIONS / sys.argv[1] / sys.argv[2]
    fine, coarse = fits(top, "pub"), fits(top, "sci")
    rows = []
    for _, c in coarse.iterrows():
        overlap = np.clip(np.minimum(fine["hi"], c["hi"]) - np.maximum(fine["lo"], c["lo"]), 0, None)
        if overlap.sum() < MIN_COVER * (c["hi"] - c["lo"]):
            continue
        w = (overlap / (fine["hi"] - fine["lo"])) / fine["err"] ** 2
        binned = float(np.sum(w * fine["depth"]) / np.sum(w))
        binned_err = float(1 / np.sqrt(np.sum(w)))
        rows.append(
            {
                "wave": 0.5 * (c["lo"] + c["hi"]),
                "nfine": int(np.sum(overlap > 0)),
                "direct": 1e6 * c["depth"],
                "err": 1e6 * c["err"],
                "binned": 1e6 * binned,
                "binned_err": 1e6 * binned_err,
            }
        )
    t = pd.DataFrame(rows)
    d = t["binned"] - t["direct"]
    z = d / t["err"]
    r = np.median(fine["hi"] / (fine["hi"] - fine["lo"]) - 0.5)
    print(f"{sys.argv[1]} {sys.argv[2]}: {len(fine)} fine bins (median R {r:.0f}), {len(coarse)} R = 100 bins")
    print(f"compared: {len(t)} R = 100 bins that the fine bins cover")
    print(f"binned minus direct, ppm: mean {d.mean():+.1f}, rms {d.std():.1f}, largest {d.abs().max():.1f}")
    print(f"in direct bin errors: mean {z.mean():+.3f}, rms {z.std():.3f}, median |z| {z.abs().median():.3f}")
    print(f"largest |z| {z.abs().max():.2f}")
    slope, const = np.polyfit(t["wave"], d, 1)
    resid = d - np.polyval([slope, const], t["wave"])
    slope_err = resid.std(ddof=2) / (t["wave"].std(ddof=0) * np.sqrt(len(t)))
    print(f"slope of the difference: {slope:+.1f} +- {slope_err:.1f} ppm/um")
    print(f"binned error over direct error: median {np.median(t['binned_err'] / t['err']):.3f}")
    print(f"median direct error {t['err'].median():.0f} ppm")
    print(t.round({"wave": 4, "direct": 1, "err": 1, "binned": 1, "binned_err": 1}).to_string(index=False))


if __name__ == "__main__":
    main()
