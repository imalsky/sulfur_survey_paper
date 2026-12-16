"""Compare the driver check's orbits and spectra (scratch/driver_test) with the kept reductions; write result.json."""

import glob
import json
import subprocess
from pathlib import Path

import pandas as pd

PAPER = Path(__file__).resolve().parents[3]
NEW, OLD = PAPER / "scratch/driver_test/data/inhouse_reductions", PAPER / "data/inhouse_reductions"
out = {
    "driver_commit": subprocess.run(
        ["git", "-C", str(PAPER), "rev-parse", "HEAD"], capture_output=True, text=True, check=True
    ).stdout.strip(),
    "targets": {},
}
for target in ("HAT-P-12b", "WASP-39b"):
    orbit = json.loads((NEW / target / "orbit.json").read_text())
    old_orbit = json.loads((OLD / target / "orbit.json").read_text())
    new_bar, old_bar = (json.loads((d / target / "compare.json").read_text()) for d in (NEW, OLD))
    rec = {"sampler": orbit["sampler"], "tilt_screen": orbit["tilt_screen"], "detectors": {}}
    for det, o in orbit["detectors"].items():
        est = o["estimates"]
        sig = {k: 0.5 * (est[k]["err_lo"] + est[k]["err_hi"]) for k in ("t0", "a", "inc", "rp")}
        old = {
            "t0": old_orbit["t0_bmjd"] - o["time_offset"],
            "a": old_orbit["a_rs"],
            "inc": old_orbit["inc"],
            "rp": old_orbit["detectors"][det]["rp"],
        }
        name = next(f for f in new_bar["science_files"] if f"_{det.upper()}_" in f)
        new_s, old_s = (pd.read_csv(d / target / "spectrum" / name) for d in (NEW, OLD))
        if len(new_s) != len(old_s) or abs(new_s["wave"] - old_s["wave"]).max() > 1e-9:
            raise ValueError(f"{target} {det}: the two spectra are not on the same bins")
        err_new = 0.5 * (new_s["rp/rs_err_low"] + new_s["rp/rs_err_hih"])
        err_old = 0.5 * (old_s["rp/rs_err_low"] + old_s["rp/rs_err_hih"])
        shift = (new_s["rp/rs"] - old_s["rp/rs"]) / err_old
        rec["detectors"][det] = {
            "white_fit_minus_old_joint_fit_sigma": {k: (est[k]["median"] - old[k]) / sig[k] for k in sig},
            "t0_bjd_tdb": o["t0_bjd_tdb"],
            "t0_err_s": sig["t0"] * 86400.0,
            "chain_over_tau_white": o["chain_over_tau"],
            "residual_step": o["residual_step"],
            "steps": o["steps"],
            "spectrum_bins": len(new_s),
            "spectrum_shift_sigma_median": float(shift.median()),
            "spectrum_shift_sigma_scatter": float(shift.std()),
            "spectrum_shift_sigma_max_abs": float(shift.abs().max()),
            "error_ratio_new_over_old_median": float((err_new / err_old).median()),
            "pass_bar_new": {
                k: new_bar["groups"][det][k]
                for k in (
                    "median_abs_resid_sigma",
                    "fraction_beyond_2sigma",
                    "median_error_ratio_ours_over_published",
                    "shortest_chain_over_tau",
                    "pass",
                )
            },
            "pass_bar_old": {
                k: old_bar["groups"][det][k]
                for k in (
                    "median_abs_resid_sigma",
                    "fraction_beyond_2sigma",
                    "median_error_ratio_ours_over_published",
                    "pass",
                )
            },
        }
    out["targets"][target] = rec
(Path(__file__).parent / "result.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
