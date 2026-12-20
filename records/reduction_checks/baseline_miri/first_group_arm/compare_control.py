"""Control (production recipe rerun from the same raw data) minus production, and arm minus control, WASP-39b MIRI LRS.

Depth = (Rp/R*)^2 on the science grid; error unit: the production bin error (2 Rp/R* x mean Rp/R* error).
Writes control_vs_production.csv and control_summary.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

P = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
T = P / "scratch/miri_tests"
NAME = "spectrum/MIRI_LRS_MIRIMAGE_R100.csv"
SUB = "data/inhouse_reductions/WASP-39b_MIRI_LRS"
ARM_BINS = (5.125, 5.875, 8.375, 8.875, 9.625)


def depths(base: Path) -> pd.DataFrame:
    t = pd.read_csv(base / NAME)
    rp = t["rp/rs"].to_numpy()
    err = 0.5 * (t["rp/rs_err_low"].to_numpy() + t["rp/rs_err_hih"].to_numpy())
    return pd.DataFrame({"wave_um": t["wave"], "lo": t["wave_low"], "hi": t["wave_hig"], "depth": rp**2 * 1e6,
                         "err": 2 * rp * err * 1e6})


def stats(d: np.ndarray, err: np.ndarray, wave: np.ndarray) -> dict:
    e = d / err
    i, j = int(np.argmax(np.abs(d))), int(np.argmax(np.abs(e)))
    return {"mean_ppm": float(d.mean()), "rms_ppm": float(np.sqrt(np.mean(d**2))), "rms_after_mean_ppm": float(d.std()),
            "largest_ppm": float(d[i]), "largest_ppm_at_um": float(wave[i]), "mean_err": float(e.mean()),
            "rms_err": float(np.sqrt(np.mean(e**2))), "largest_err": float(e[j]), "largest_err_at_um": float(wave[j])}


prod, ctrl, arm = depths(P / SUB), depths(T / "control_tree" / SUB), depths(T / "arm_tree" / SUB)
for x in (ctrl, arm):
    if not (np.allclose(prod["lo"], x["lo"]) and np.allclose(prod["hi"], x["hi"])):
        raise SystemExit("the science grids differ")
w, err = prod["wave_um"].to_numpy(), prod["err"].to_numpy()
dc = (ctrl["depth"] - prod["depth"]).to_numpy()
da = (arm["depth"] - prod["depth"]).to_numpy()
dac = (arm["depth"] - ctrl["depth"]).to_numpy()
out = pd.DataFrame({"wave_um": w, "prod_err_ppm": err, "control_minus_prod_ppm": dc, "control_minus_prod_err": dc / err,
                    "arm_minus_prod_ppm": da, "arm_minus_prod_err": da / err, "arm_minus_control_ppm": dac,
                    "arm_minus_control_err": dac / err, "err_ratio_control_over_prod": ctrl["err"] / err})
out.to_csv(T / "control_vs_production.csv", index=False, float_format="%.4f")
print(out.to_string(index=False, float_format=lambda x: f"{x:8.3f}"))
floor = stats(dc, err, w)
summary = {"control_minus_production": floor, "arm_minus_production": stats(da, err, w),
           "arm_minus_control": stats(dac, err, w),
           "median_err_ratio_control_over_prod": float(out["err_ratio_control_over_prod"].median()),
           "arm_bins": {str(b): {"arm_minus_prod_err": float(out.loc[np.isclose(w, b), "arm_minus_prod_err"].iloc[0]),
                                 "control_minus_prod_err": float(out.loc[np.isclose(w, b), "control_minus_prod_err"].iloc[0]),
                                 "arm_minus_control_err": float(out.loc[np.isclose(w, b), "arm_minus_control_err"].iloc[0])}
                        for b in ARM_BINS}}
g = json.loads((T / "control_tree" / SUB / "compare.json").read_text())["groups"]["mirimage"]
summary["pass_bar_control"] = {k: g.get(k) for k in ("offset_ppm", "median_abs_resid_sigma", "fraction_beyond_2sigma",
                                                     "median_error_ratio_ours_over_published", "slope_over_scaled_err",
                                                     "shortest_chain_over_tau", "pass")}
print(json.dumps(summary, indent=1))
(T / "control_summary.json").write_text(json.dumps(summary, indent=1))
