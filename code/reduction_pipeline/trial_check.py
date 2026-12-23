"""Check the finished trial visits (TRIAL of run_queue.py) against limits set before the run; exit 1 if any fails.

usage: trial_check.py

compare.py has already passed each visit against its published spectrum, or failed it only on checks accepted before,
and its sampled fits against least squares. This compares the new spectra with the ones expected from the test copies
(data/inhouse_reductions/trial_expected/, made by records/reduction_checks/trial_expected/build.py). Both use the same
photons, so they should agree far inside their errors: a mistake in the new steps, not noise, is what moves them. Some
new steps move a spectrum by less than those limits, so the saved files of each run are also read for proof that every
step ran, and that every fit used the planet's one orbit.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from miri_sky import SKY_EXCESS_FILE
from planet_orbit import NOT_SETTING_ORBIT, visits_of
from reduce import PAPER, STAGE3_COMPLETE, detectors, in_fit_band, load_settings, newest_dir, revision_of, topdir_of
from scipy.stats import chi2

EXPECTED = PAPER / "data" / "inhouse_reductions" / "trial_expected"
PLANET = "WASP-39b"
PPM = 1e6
EDGE_TOL_UM = 1e-5
ORBIT_TOL = 1e-9  # a parameter file holds every digit of orbit.json
MAX_MEAN_SHIFT = 0.5  # weighted mean of new - expected, in the median error of a bin
MAX_MEDIAN_SHIFT = 0.5  # median of |new - expected|, in each bin's error
MAX_BIN_SHIFT = 2.0  # largest |new - expected| of a bin, in its error
MAX_SLOPE_SHIFT = 1.0  # slope of new - expected, in the error the bins' errors give a slope
ERROR_RATIO_RANGE = (0.8, 1.25)  # median of the new error over the expected one
MIN_ORBIT_PROBABILITY = 1e-3  # of the rise in chi-square when the planet's detectors share one orbit


def expected_file(visit: str, det: str) -> Path:
    """Return the file of the spectrum expected of a trial visit's detector."""
    return EXPECTED / f"{load_settings(visit, det)['mode']}_{det.upper()}_R100.csv"


def missing_references() -> list[str]:
    """Return the names of the expected spectra that are not on disk."""
    files = [expected_file(v, d) for v in visits_of(PLANET) for d in detectors(v)]
    return [f.name for f in files if not f.exists()]


def depths(table: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return the depths of a survey spectrum file and their errors, ppm."""
    rp = table["rp/rs"].to_numpy()
    err = 0.5 * (table["rp/rs_err_low"] + table["rp/rs_err_hih"]).to_numpy()
    return rp**2 * PPM, 2 * rp * err * PPM


def spectrum_problems(new: pd.DataFrame, expected: pd.DataFrame, band: list[float]) -> tuple[str, list[str]]:
    """Compare a new spectrum with the expected one inside the fit band.

    Parameters
    ----------
    new, expected : DataFrame
        Survey spectrum files: wave, wave_low, wave_hig (um), rp/rs and its errors, one row a bin.
    band : list of float
        Fit band, um.

    Returns
    -------
    tuple of str and list of str
        One line of the measured numbers, and the limits they break.
    """
    edges = ["wave_low", "wave_hig"]
    if len(new) != len(expected) or np.any(np.abs(new[edges].to_numpy() - expected[edges].to_numpy()) > EDGE_TOL_UM):
        return "", [f"{len(new)} bins, not the {len(expected)} expected ones or not their edges"]
    use = in_fit_band(band, new["wave_low"].to_numpy(), new["wave_hig"].to_numpy())
    (d, e), (d0, e0) = ((x[use] for x in depths(t)) for t in (new, expected))
    if not (np.isfinite(d).all() and np.isfinite(e).all() and (e > 0).all()):
        return "", ["a bin has no finite depth or error"]
    wave, weight, shift = new["wave"].to_numpy()[use], e**-2, d - d0
    mean = float(np.average(shift, weights=weight))
    x = wave - np.average(wave, weights=weight)
    slope_err = float(np.sum(weight * x**2) ** -0.5)
    slope = float(np.sum(weight * x * shift)) * slope_err**2
    middle, ratio = float(np.median(np.abs(shift) / e)), float(np.median(e / e0))
    largest = float(np.max(np.abs(shift) / e))
    limits = {
        f"mean shift over {MAX_MEAN_SHIFT} of a bin's error": abs(mean) <= MAX_MEAN_SHIFT * np.median(e),
        f"median shift over {MAX_MEDIAN_SHIFT} errors": middle <= MAX_MEDIAN_SHIFT,
        f"a bin's shift over {MAX_BIN_SHIFT} errors": largest <= MAX_BIN_SHIFT,
        f"slope shift over {MAX_SLOPE_SHIFT} of its error": abs(slope) <= MAX_SLOPE_SHIFT * slope_err,
        f"error ratio outside {ERROR_RATIO_RANGE}": ERROR_RATIO_RANGE[0] <= ratio <= ERROR_RATIO_RANGE[1],
    }
    line = (
        f"mean {mean:+.0f} ppm of {np.median(e):.0f}, median shift {middle:.2f} and largest {largest:.2f} errors, "
        f"slope {slope:+.1f} of {slope_err:.1f} ppm/um, error ratio {ratio:.2f}"
    )
    return line, [name for name, good in limits.items() if not good]


def fit_problems(folder: Path, s: dict, entry: dict) -> list[str]:
    """Return what the saved Stage 5 fits of a detector lack: the shared orbit held in each, and their free terms.

    folder is its Stage5_sci, s its settings and entry its part of orbit.json. Eureka! copies the parameter file beside
    each result, which lists the parameters it fitted.
    """
    results = sorted(folder.glob("chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"))
    held = {"a": entry["a_rs"], "inc": entry["inc"], "t0": entry["t0_bmjd"] - entry["time_offset"]}
    free = {"rp", "c0", "c1", "scatter_mult"} | {f"step{i}" for i in range(len(s["tilt_events"]))}
    for on, terms in ((s["ramp"], ("r0", "r1")), (s["trace_terms"], ("ypos", "ywidth")), (s["noise_gp"], ("A", "m"))):
        free |= set(terms) if on else set()
    problems = set() if results else {"no Stage 5 fit"}
    for f in results:
        lines = [w for line in (f.parent / "S5_fit_par.epf").read_text().splitlines() if (w := line.split())]
        rows = {w[0]: w for w in lines}
        for name, value in held.items():
            if rows[name][2] != "'fixed'" or abs(float(rows[name][1]) - value) > ORBIT_TOL:
                problems.add(f"a fit holds {name} at {rows[name][1:3]}, not fixed at the planet's {value}")
        fitted = set(pd.read_csv(f)["Parameter"])
        if fitted != free:
            problems.add(f"a fit has the free terms {sorted(fitted)}, not {sorted(free)}")
    return sorted(problems)


def step_problems(visit: str, det: str, s: dict) -> list[str]:
    """Return which of the steps new in this recipe left no trace in the files of a detector's Stages 1-3."""
    top = topdir_of(visit)
    run = top / newest_dir(top, det, "Stage3", revision_of(visit))
    problems = []
    if s["mode"] == "MIRI_LRS":
        lines = [line.split() for f in (top / "ecf" / det / "s1").glob("S1_*.ecf") for line in f.open()]
        for key, missing in (
            ("skip_firstframe", "the first group was not dropped"),
            ("skip_emicorr", "the 390 Hz noise was not removed"),
        ):
            values = [words[1] for words in lines if words and words[0] == key]
            if values != ["False"]:
                problems.append(f"{key} is {values} in the saved Stage 1 file: {missing}")
        if not list(run.rglob(SKY_EXCESS_FILE)):
            problems.append("no map of the sky left under the trace")
    if s["template_set"] == "nircam" and not any("Row medians" in f.read_text() for f in run.rglob("S3_*.log")):
        problems.append("the row-by-row noise was not subtracted")
    if s["mode"] == "SOSS":
        found = len(json.loads((run / STAGE3_COMPLETE).read_text()).get("field_stars", []))
        if found != len(s["field_stars"]):
            problems.append(f"{found} neighbouring stars subtracted, not {len(s['field_stars'])}")
        if any(f.read_text().count("differential") != 2 for f in (top / "ecf" / "soss").glob("*pass.yaml")):
            problems.append("a pass does not scale the background on both sides of its step in Stages 1 and 2")
    return problems


def orbit_problems(orbits: dict[str, dict], setting: list[str]) -> tuple[str, list[str]]:
    """Check the planet's shared orbit, saved in each visit's orbit.json.

    Parameters
    ----------
    orbits : dict of str to dict
        The orbit.json of each visit.
    setting : list of str
        "VISIT DETECTOR" of the light curves that must have set the orbit.

    Returns
    -------
    tuple of str and list of str
        One line of the measured numbers, and what is wrong.
    """
    shared = next(iter(orbits.values()))["planet_orbit"]
    probability = float(chi2.sf(shared["chi2_rise"], shared["chi2_rise_dof"]))
    entries = [e for o in orbits.values() for e in o["detectors"].values()]
    good = {
        "the visits hold different shared orbits": all(o["planet_orbit"] == shared for o in orbits.values()),
        f"set by {sorted(shared['set_by'])}, not {sorted(setting)}": sorted(shared["set_by"]) == sorted(setting),
        "a detector does not hold the shared orbit": all(
            (e["a_rs"], e["inc"]) == (shared["a_rs"], shared["inc"]) for e in entries
        ),
        f"probability under {MIN_ORBIT_PROBABILITY}": probability >= MIN_ORBIT_PROBABILITY,
    }
    line = (
        f"a/R* {shared['a_rs']:.3f} +- {shared['a_err']:.3f}, b {shared['b']:.4f} +- {shared['b_err']:.4f}, chi-square "
        f"rises {shared['chi2_rise']:.1f} for {shared['chi2_rise_dof']} parameters (probability {probability:.1e})"
    )
    return line, [text for text, ok in good.items() if not ok]


def main() -> int:
    """Check every detector of the trial planet and its shared orbit; print one line each."""
    failed = False
    visits = visits_of(PLANET)
    orbits = {v: json.loads((topdir_of(v) / "orbit.json").read_text()) for v in visits}
    setting = []
    for visit in visits:
        top = topdir_of(visit)
        for det in detectors(visit):
            s = load_settings(visit, det)
            if det not in NOT_SETTING_ORBIT and not s["fixed_orbit"]:
                setting.append(f"{visit} {det}")
            expected = expected_file(visit, det)
            line, broken = spectrum_problems(
                pd.read_csv(top / "spectrum" / expected.name), pd.read_csv(expected), s["fit_band_um"]
            )
            broken += fit_problems(top / det / "Stage5_sci", s, orbits[visit]["detectors"][det])
            broken += step_problems(visit, det, s)
            print(f"{visit} {det}: {line}" + (f" FAILED: {'; '.join(broken)}" if broken else " ok"))
            failed |= bool(broken)
    line, broken = orbit_problems(orbits, setting)
    print(f"{PLANET}: {line}" + (f" FAILED: {'; '.join(broken)}" if broken else " ok"))
    failed |= bool(broken)
    print("TRIAL_CHECK " + ("FAILED" if failed else "PASSED"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
