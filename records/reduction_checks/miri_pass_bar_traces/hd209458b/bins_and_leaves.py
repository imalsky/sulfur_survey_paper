"""HD 209458b MIRI pass bar: per-bin residuals, and the bar between our spectrum and each of Chubb et al.'s leaves.

Reads our Stage 5 `pub` fits (the 20 bins inside 5-10 um), the pinned reference (leaf 3) and the record's
four-leaf table (Zenodo 20089901). The bar statistics are those of code/reduction_pipeline/compare.py group_bar
(sigma = hypot of the two errors, one weighted offset, median |resid|, fraction beyond 2, error ratio, slope over
its error scaled by sqrt(chi2/dof)). Writes bins.csv and prints the bar for each pair.

usage: python bins_and_leaves.py
"""

import glob
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
VISIT = PAPER / "data/inhouse_reductions/HD209458b_MIRI_LRS"
RAW = PAPER / "records/published_spectra/raw/zenodo_20089901_HD209458b_MIRI_ChubbGrant"
PINNED = PAPER / "records/published_spectra/pass_bar_references/HD209458b/MIRI_LRS_Chubb_pinned.csv"
HERE = Path(__file__).resolve().parent
NBIN = 20  # the published bins inside the 5-10 um fit band


def bar(d1, e1, d2, e2, wave) -> dict:
    """compare.py group_bar on depths d1 (ours) against d2 (reference), errors e1, e2 (depth units)."""
    sigma = np.hypot(e1, e2)
    w = 1 / sigma**2
    off = np.sum(w * (d1 - d2)) / np.sum(w)
    diff = d1 - off - d2
    resid = diff / sigma
    x = wave - wave.mean()
    coef, cov = np.polyfit(x, diff, 1, w=1 / sigma, cov="unscaled")
    chi2 = np.sum(((diff - np.polyval(coef, x)) / sigma) ** 2) / (len(x) - 2)
    return {
        "median": float(np.median(np.abs(resid))),
        "frac2": float(np.mean(np.abs(resid) > 2)),
        "ratio": float(np.median(e1 / e2)),
        "offset_ppm": off * 1e6,
        "slope_ppm_um": coef[0] * 1e6,
        "slope_sig": float(abs(coef[0]) / np.sqrt(cov[0, 0] * chi2)),
        "resid": resid,
    }


def ours() -> pd.DataFrame:
    """Our 20 compared bins: depth and error as compare.py forms them."""
    rows = []
    for f in glob.glob(str(VISIT / "mirimage/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv")):
        t = pd.read_csv(f).set_index("Parameter")
        rp = t.loc["rp", "50th"]
        err = 0.5 * (t.loc["rp", "84th"] - t.loc["rp", "16th"])
        rows.append({"ch": int(f.rsplit("_ch", 1)[1].split(".")[0]), "depth": rp**2, "err": 2 * rp * err})
    o = pd.DataFrame(rows).sort_values("ch").reset_index(drop=True)
    edges = np.loadtxt(VISIT / "mirimage/bins_pub.txt")
    o["wave"] = edges.mean(1)
    return o


def main() -> None:
    o = ours()
    pin = pd.read_csv(PINNED).iloc[:NBIN]
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    pub_d = pin["rp/rs"].to_numpy() ** 2
    pub_e = 2 * pin["rp/rs"].to_numpy() * pin["rp/rs_err_low"].to_numpy()
    wave = o["wave"].to_numpy()
    b = bar(o["depth"].to_numpy(), o["err"].to_numpy(), pub_d, pub_e, wave)
    out = pd.DataFrame(
        {
            "wave_um": wave,
            "ours_ppm": o["depth"] * 1e6,
            "ours_err_ppm": o["err"] * 1e6,
            "pub_ppm": pub_d * 1e6,
            "pub_err_ppm": pub_e * 1e6,
            "diff_minus_offset_ppm": (o["depth"] - pub_d) * 1e6 - b["offset_ppm"],
            "resid": b["resid"],
        }
    )
    for k in range(4):
        out[f"leaf{k + 1}_ppm"] = leaves[:, 1 + 2 * k] * 1e6
        out[f"leaf{k + 1}_err_ppm"] = leaves[:, 2 + 2 * k] * 1e6
    out.to_csv(HERE / "bins.csv", index=False, float_format="%.4f")
    print(
        "check: leaf 3 column equals the pinned reference:",
        np.allclose(leaves[:, 5], pub_d, rtol=1e-8),
        np.allclose(leaves[:, 6], pub_e, rtol=1e-6),
    )
    print(
        f"ours vs pinned leaf 3: median {b['median']:.4f} frac2 {b['frac2']:.3f} ratio {b['ratio']:.4f} "
        f"offset {b['offset_ppm']:.1f} slope {b['slope_ppm_um']:.2f} ({b['slope_sig']:.2f})"
    )
    print("per bin, sorted by |resid|:")
    print(
        out[["wave_um", "ours_err_ppm", "pub_err_ppm", "diff_minus_offset_ppm", "resid"]]
        .reindex(out["resid"].abs().sort_values(ascending=False).index)
        .to_string(index=False, float_format="%.3f")
    )
    names = {k: (leaves[:, 1 + 2 * k], leaves[:, 2 + 2 * k]) for k in range(4)}
    names["ours"] = (o["depth"].to_numpy(), o["err"].to_numpy())
    print("\nbar between pairs (first as 'ours'): median, frac2, err ratio, slope ppm/um (scaled sigmas)")
    pairs = [("ours", 0), ("ours", 1), ("ours", 2), ("ours", 3), (0, 2), (1, 2), (3, 2), (0, 1), (1, 3), (0, 3)]
    for a, c in pairs:
        r = bar(*names[a], *names[c], wave)
        la = a if a == "ours" else f"leaf{a + 1}"
        print(
            f"{la:6s} vs leaf{c + 1}: median {r['median']:.3f} frac2 {r['frac2']:.2f} ratio {r['ratio']:.3f} "
            f"offset {r['offset_ppm']:7.1f} slope {r['slope_ppm_um']:7.2f} ({r['slope_sig']:.2f})"
        )
    # Which bins set the median: the 10th and 11th largest of the 20 |resid|
    s = np.sort(np.abs(b["resid"]))
    print(
        f"\n|resid| order statistics: 10th {s[9]:.3f} 11th {s[10]:.3f}; bins above 0.5: "
        f"{int(np.sum(s > 0.5))} of {len(s)}; red half (>7.5 um) median "
        f"{np.median(np.abs(b['resid'][wave > 7.5])):.3f}, blue half {np.median(np.abs(b['resid'][wave < 7.5])):.3f}"
    )


if __name__ == "__main__":
    main()
