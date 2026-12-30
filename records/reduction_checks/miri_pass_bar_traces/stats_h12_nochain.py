"""Pass-bar statistics of each HAT-P-12b MIRI Stage 5 variant against the pinned published spectrum.

usage: python -I stats.py OUT_CSV VARIANT_TOPDIR [VARIANT_TOPDIR ...]

Each VARIANT_TOPDIR mirrors the product layout (mirimage/Stage5_pub/chunk*/..., mirimage/bins_pub.txt,
orbit.json). The statistics are compare.group_bar's, called directly; the chain floor is lowered to 0 so a short
chain is reported rather than refused (its value is written). Per-bin rows go to OUT_CSV with "_bins" added.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
import compare  # noqa: E402

compare.MIN_CHAIN_OVER_TAU = 0.0
from reduce import ChainLength  # noqa: E402

compare.chain_over_tau = lambda *a: ChainLength(float("nan"), "rp", None, None, {})  # chains deleted
PUB = PAPER / "records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke_pinned.csv"


def one(topdir: Path) -> tuple[dict, pd.DataFrame]:
    g = compare.group_bar(topdir, "mirimage", str(PUB), 50, 7000, [5.0, 10.0])
    wave, d_pub, e_pub, d_ours, e_ours, resid = g.pop("_plot")
    keys = (
        "offset_ppm",
        "median_abs_resid_sigma",
        "fraction_beyond_2sigma",
        "median_error_ratio_ours_over_published",
        "slope_over_scaled_err",
        "chi2_per_dof_about_line",
        "median_scatter_mult",
        "shortest_chain_over_tau",
        "pass",
    )
    row = {
        "variant": topdir.name,
        **{k: g[k] for k in keys},
        "median_err_ours_ppm": float(np.median(e_ours) * 1e6),
        "median_err_pub_ppm": float(np.median(e_pub) * 1e6),
        "rms_diff_ppm": float(np.sqrt(np.mean((d_ours - d_pub) ** 2)) * 1e6),
        "corr_err_with_pub": float(np.corrcoef(e_ours, e_pub)[0, 1]),
    }
    bins = pd.DataFrame(
        {
            "variant": topdir.name,
            "wave": wave,
            "d_pub_ppm": d_pub * 1e6,
            "e_pub_ppm": e_pub * 1e6,
            "d_ours_minus_offset_ppm": d_ours * 1e6,
            "d_ours_raw_ppm": (d_ours + g["offset_ppm"] / 1e6) * 1e6,
            "e_ours_ppm": e_ours * 1e6,
            "resid_sigma": resid,
        }
    )
    return row, bins


def main() -> None:
    out = Path(sys.argv[1])
    rows, bins = [], []
    for d in sys.argv[2:]:
        r, b = one(Path(d))
        rows.append(r)
        bins.append(b)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    t = pd.DataFrame(rows)
    ref = bins[0]  # the first topdir is the control
    t["median_err_vs_control"] = [float(np.median(b.e_ours_ppm / ref.e_ours_ppm)) for b in bins]
    t["rms_depth_change_vs_control_ppm"] = [
        float(np.sqrt(np.mean((b.d_ours_raw_ppm - ref.d_ours_raw_ppm) ** 2))) for b in bins
    ]
    t["mean_depth_change_vs_control_ppm"] = [float(np.mean(b.d_ours_raw_ppm - ref.d_ours_raw_ppm)) for b in bins]
    t.to_csv(out, index=False)
    pd.concat(bins).to_csv(out.with_name(out.stem + "_bins.csv"), index=False)


if __name__ == "__main__":
    main()
