"""One line per detector: how each in-house spectrum differs from its published one, now and before the full rerun, and the cause.

Reads each visit's compare.json (now, and from git before the rerun), accepted_comparisons.csv and causes.csv, which is written
by hand from the logs beside it and the entries of notes.md. Writes differences.csv. Run with any Python that has numpy.
"""

import csv
import json
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
REDUCED = Path("data/inhouse_reductions")
BEFORE_RERUN = "d5ed2f0b^"
NOT_IN_SURVEY = {"WASP-127b", "WASP-94Ab"}
PPM = 1e6


def mean_error_ppm(published: str, n_bins: int) -> float:
    """Return the error of the published spectrum's mean depth, ppm: its median bin error over the root of the bins compared."""
    with open(PAPER / published) as f:
        rows = list(csv.DictReader(f))
    err = [PPM * float(r["rp/rs"]) * (float(r["rp/rs_err_low"]) + float(r["rp/rs_err_hih"])) for r in rows]
    return float(np.median(err)) / n_bins**0.5


def before(path: Path, detector: str) -> dict:
    """Return the detector's comparison before the rerun, or an empty one if it had none."""
    done = subprocess.run(["git", "-C", PAPER, "show", f"{BEFORE_RERUN}:{path}"], capture_output=True, text=True, check=False)
    return json.loads(done.stdout)["groups"].get(detector, {}) if done.returncode == 0 else {}


def main() -> None:
    """Write differences.csv."""
    with open(HERE / "causes.csv") as f:
        causes = {(r["visit"], r["detector"]): r for r in csv.DictReader(f)}
    with open(PAPER / REDUCED / "accepted_comparisons.csv") as f:
        accepted = {(r["target"], r["detector"]) for r in csv.DictReader(f)}
    table = []
    for record in sorted((PAPER / REDUCED).glob("*/compare.json")):
        visit = record.parent.name
        if visit in NOT_IN_SURVEY:
            continue
        for detector, now in json.loads(record.read_text())["groups"].items():
            key = (visit, detector)
            cause = causes.pop(key)
            old = before(REDUCED / visit / "compare.json", detector)
            table.append(
                {
                    "visit": visit,
                    "detector": detector,
                    "published": now["published"],
                    "result": "passes" if now["pass"] else "accepted" if key in accepted else "not accepted",
                    "failed_checks": "; ".join(k for k, ok in now["checks"].items() if not ok),
                    "offset_ppm": round(now["offset_ppm"], 1),
                    "offset_over_mean_error": round(now["offset_ppm"] / mean_error_ppm(now["published_file"].replace("data/", "records/", 1), now["n_bins"]), 1),
                    "slope_ppm_per_um": round(now["slope_ppm_per_um"], 1),
                    "slope_scaled_errors": round(now["slope_over_scaled_err"], 1),
                    "median_sigma": round(now["median_abs_resid_sigma"], 2),
                    "error_ratio": round(now["median_error_ratio_ours_over_published"], 2),
                    "evidence": cause["evidence"],
                    "cause": cause["cause"],
                    "offset_left_ppm": cause["left_ppm"],
                    "passed_before_rerun": old.get("pass", ""),
                    "offset_before_rerun_ppm": round(old["offset_ppm"], 1) if old else "",
                }
            )
    if causes:
        raise ValueError(f"causes.csv has rows with no comparison: {sorted(causes)}")
    with open(HERE / "differences.csv", "w", newline="") as f:
        out = csv.DictWriter(f, table[0], lineterminator="\n")
        out.writeheader()
        out.writerows(table)


if __name__ == "__main__":
    main()
