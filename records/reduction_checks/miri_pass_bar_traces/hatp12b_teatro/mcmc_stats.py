"""Pass bar of the emcee variants with compare.group_bar unchanged, and residual diagnostics.

usage: python -I mcmc_stats.py OUT_CSV

Rows: production (CASCADe pinned, TEATRO screens), M_t200_lin (trim 200, no ramp; same references), T_control
(production model on TEATRO's own rows; reference MIRI_LRS_TEATRO_rows.csv). group_bar's nkept is each run's own
(nsteps - nburn); the chain floor is lowered to 0 and the shortest chain is reported.
Diagnostics per channel (production vs M_t200_lin): scatter_mult median, and the mean residual (ppm) of the first
50 kept integrations and of the last 50 before ingress.
"""

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import ascii

PAPER = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
HERE = PAPER / "scratch/h12_miri_why"
sys.path.insert(0, str(PAPER / "code" / "reduction_pipeline"))
import compare  # noqa: E402

compare.MIN_CHAIN_OVER_TAU = 0.0
PROD = PAPER / "data/inhouse_reductions/HAT-P-12b_MIRI_LRS"
CAS = PAPER / "records/published_spectra/pass_bar_references/HAT-P-12b/MIRI_LRS_Heinke_pinned.csv"
RUNS = [
    (
        PROD,
        7000,
        [
            ("CASCADe", CAS),
            ("TEATRO_screen", HERE / "MIRI_LRS_TEATRO_on_ours.csv"),
            ("TEATRO_screen_0006", HERE / "MIRI_LRS_TEATRO_0006_on_ours.csv"),
        ],
    ),
    (
        HERE / "runs/M_t200_lin",
        2000,
        [
            ("CASCADe", CAS),
            ("TEATRO_screen", HERE / "MIRI_LRS_TEATRO_on_ours.csv"),
            ("TEATRO_screen_0006", HERE / "MIRI_LRS_TEATRO_0006_on_ours.csv"),
        ],
    ),
    (HERE / "runs/T_control", 3000, [("TEATRO_rows", HERE / "MIRI_LRS_TEATRO_rows.csv")]),
]
KEYS = (
    "n_bins",
    "offset_ppm",
    "median_abs_resid_sigma",
    "fraction_beyond_2sigma",
    "median_error_ratio_ours_over_published",
    "slope_ppm_per_um",
    "slope_err_scaled_ppm_per_um",
    "slope_over_scaled_err",
    "chi2_per_dof_about_line",
    "median_scatter_mult",
    "shortest_chain_over_tau",
    "pass",
)
T_INGRESS = 60102.5957151488 - 2.3376 / 48 - 60102.0


def residuals(top: Path) -> pd.DataFrame:
    rows = []
    for f in sorted(glob.glob(str(top / "mirimage/Stage5_pub/chunk*/S5_*/*/S5_*_Table_Save_ch*.txt"))):
        t = ascii.read(f, format="ecsv")
        r = np.asarray(t["residuals"]) * 1e6
        tt = np.asarray(t["time"])
        pre = tt < T_INGRESS
        rows.append(
            {
                "ch": int(f.rsplit("_ch", 1)[1][:2]),
                "wave": float(t["wavelength"][0]),
                "first50_ppm": np.mean(r[:50]),
                "last50_pre_ppm": np.mean(r[pre][-50:]),
                "rms_ppm": np.std(r),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    out = []
    for top, nkept, refs in RUNS:
        if not (top / "mirimage/Stage5_pub").exists() and top != PROD:
            print(f"{top.name}: no fits yet")
            continue
        for name, ref in refs:
            try:
                g = compare.group_bar(top, "mirimage", str(ref), 50, nkept, [5.0, 10.0])
            except (ValueError, FileNotFoundError, KeyError) as e:
                print(f"{top.name} vs {name}: {e}")
                continue
            wave, d_pub, e_pub, d_ours, e_ours, resid = g.pop("_plot")
            far = [f"{w:.3f}:{r:+.2f}" for w, r in zip(wave, resid) if abs(r) > 2]
            out.append(
                {"ours": top.name, "reference": name, **{k: g[k] for k in KEYS}, "bins_beyond_2sigma": " ".join(far)}
            )
    t = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(t.round(3).to_string(index=False))
    t.to_csv(sys.argv[1], index=False)
    if (HERE / "runs/M_t200_lin/mirimage/Stage5_pub").exists():
        a, b = residuals(PROD), residuals(HERE / "runs/M_t200_lin")
        sm = {}
        for top in (PROD, HERE / "runs/M_t200_lin"):
            f = compare.fitted_rp(top, "mirimage", "pub", 50, 7000 if top == PROD else 2000)
            sm[top.name] = f["scatter_mult"].to_numpy()
        d = a.merge(b, on=["ch", "wave"], suffixes=("_prod", "_t200lin"))
        d["scatter_mult_prod"], d["scatter_mult_t200lin"] = sm[PROD.name], sm["M_t200_lin"]
        print(d.round(3).to_string(index=False))
        d.to_csv(Path(sys.argv[1]).with_name("residual_diagnostics.csv"), index=False)


if __name__ == "__main__":
    main()
