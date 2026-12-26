"""Give every survey planet its SO2 significance, and rewrite the table of all of them.

    python run_survey.py

The user timer ``so2-significance`` runs it every 15 minutes. Nothing is fitted until every planet's retrieval has
finished on the survey's present errors and passed its end check. Each planet is fitted with equilibrium gases and with
free ones, and again only if its spectrum or the method changes. Results:
``data/so2_significance/<run>/<chemistry>/result.json`` and ``data/so2_significance/so2_significance.csv``.
"""

import csv
import fcntl
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from gas_removal import CHEMISTRIES, fingerprint

ROOT = Path("/home/imalsky/VULCAN_Project")
RETRIEVAL = ROOT / "vulcan-retrieval"
RUNS = RETRIEVAL / "output/survey"
OUT = ROOT / "sulfur_survey_paper/data/so2_significance"
N_PLANETS = 15  # in the survey
CPUS = "8-63,72-95"  # the CPUs this account may use on the workstation
MAX_THREADS = 80  # by all of this account's jobs together
ERROR_RTOL = 1e-6  # the errors a run holds went through a table of 10 digits
NPROC = 24  # processes for one planet; a batch of 96 spectra is then four rounds
ENVIRONMENT = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    # Without these a third of the time goes to handing the opacity arrays back to the system and asking again.
    "MALLOC_MMAP_THRESHOLD_": "4000000000",
    "MALLOC_TRIM_THRESHOLD_": "8000000000",
    "MALLOC_TOP_PAD_": "500000000",
}


def passed_end_check(run: Path) -> bool:
    """Say whether the retrieval in ``run`` finished and its end check gave no warning."""
    path = run / "nautilus_summary.json"
    if not path.exists():
        return False
    summary = json.loads(path.read_text())
    spot, guards = summary.get("spot_check") or {}, summary.get("warm_start_guards") or {}
    clean = spot.get("status") == "done" and not spot.get("warnings") and not guards.get("warnings")
    return bool(summary.get("finished") and clean)


def has_present_errors(run: Path) -> bool:
    """Say whether the retrieval was fitted with the bins, errors and correlations its planet's run files hold now."""
    config = json.loads((run / "config.json").read_text())
    with (
        np.load(run / "observations.npz") as fitted,
        np.load(RETRIEVAL / "data/survey" / Path(config["obs_dir"]).name / config["obs_correlation"]) as present,
    ):
        return all(
            fitted[key].shape == present[key].shape and np.allclose(fitted[key], present[key], rtol=ERROR_RTOL, atol=0)
            for key in ("wl_lo", "wl_hi", "sigma", "correlation")
        )


def is_current(run: Path, chemistry: str) -> bool:
    """Say whether the run already has a result of this chemistry for the spectrum and settings it holds now."""
    result = OUT / run.name / chemistry / "result.json"
    if not result.exists():
        return False
    return bool(json.loads(result.read_text())["fingerprint"] == fingerprint(run, chemistry))


def free_threads() -> float:
    """Return how many of this account's threads are not in use, from the CPU share of its processes."""
    listing = subprocess.run(["ps", "-u", str(os.getuid()), "-o", "pcpu="], capture_output=True, text=True, check=True)
    return MAX_THREADS - sum(float(v) for v in listing.stdout.split()) / 100


def fit(case: tuple[Path, str]) -> int:
    """Fit one planet with one chemistry and return the exit code."""
    run, chemistry = case
    folder = OUT / run.name / chemistry
    folder.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).resolve().parent / "gas_removal.py"
    arguments = map(str, (script, run, chemistry, folder, NPROC))
    command = ["taskset", "-c", CPUS, sys.executable, "-W", "ignore", *arguments]
    with (folder / "fit.log").open("a") as log:
        return subprocess.run(command, stdout=log, stderr=log, env=os.environ | ENVIRONMENT, check=False).returncode


def write_table(cases: list[tuple[Path, str]]) -> None:
    """Rewrite the table from the results of ``cases`` that are current; one whose new fit failed has no row."""
    rows = []
    for run, chemistry in cases:
        if not is_current(run, chemistry):
            continue
        r = json.loads((OUT / run.name / chemistry / "result.json").read_text())
        chi2 = {name: f["best_chi2"] for name, f in r["fits"].items()}
        rows.append({
            "run": r["run"],
            "chemistry": r["chemistry"],
            "ln_b": f"{r['ln_b']:.2f}",
            "sigma": "" if r["sigma"] is None else f"{r['sigma']:.1f}",
            "bins": r["n_bins"],
            "chi2_with_so2": f"{chi2['with_SO2']:.1f}",
            "chi2_without_so2": f"{chi2['without_SO2']:.1f}",
            "log10_so2_16_50_84": " ".join(f"{v:.2f}" for v in r["fits"]["with_SO2"]["posterior_16_50_84"]["log_so2"]),
        })  # fmt: skip
    if rows:
        table = OUT / "so2_significance.csv"
        part = table.with_suffix(".part")
        with part.open("w", newline="") as f:
            writer = csv.DictWriter(f, rows[0])
            writer.writeheader()
            writer.writerows(rows)
        part.replace(table)


def main() -> int:
    """Fit the planets that are due, as many at once as the free threads allow."""
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / ".lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 0  # the last call is still fitting
        passed = [
            run for run in sorted(RUNS.glob("*_all_nautilus")) if passed_end_check(run) and has_present_errors(run)
        ]
        if len(passed) < N_PLANETS:
            return 0
        cases = [(run, chemistry) for run in passed for chemistry in CHEMISTRIES]
        write_table(cases)
        due = [case for case in cases if not is_current(*case)]
        lanes = int(free_threads() // NPROC)
        if not due or lanes < 1:
            return 0
        with ThreadPoolExecutor(lanes) as pool:
            codes = dict(zip([f"{run.name} {chemistry}" for run, chemistry in due], pool.map(fit, due), strict=True))
        write_table(cases)
    failed = [name for name, code in codes.items() if code]
    print(f"fitted {len(codes) - len(failed)}; failed: {failed or 'none'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
