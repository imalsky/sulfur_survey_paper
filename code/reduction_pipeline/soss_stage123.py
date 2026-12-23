"""Stages 1-3 of one NIRISS SOSS visit with exoTEDRF: a first pass, then the standard pass fed with its products.

usage:
  soss_stage123.py TARGET --exotedrf-python PY [--targets TOML] [--topdir DIR]   both passes, then the conversion
  soss_stage123.py part YAML PART WORK_DIR [--jump FILE] [--first-pass] [--stage3-centroids CSV]
                                                                           [--field-stars NPZ]   one part

The first form runs in the driver's Python and starts the second form in the exoTEDRF 2.0.0 Python, one process per
part (1a: Stage 1 to the jump step; 1b: ramp fit and gain scale, one process per segment; 2; 3). The configuration
is templates/SOSS/run_DMS.yaml, the SOSS baseline record's. The first pass has the three first-pass inputs unset;
its pixel flags, white light curve and trace centroids feed the second pass, whose Stage 3 spectra
soss_to_specdata.py converts for the driver's Stage 4. The light of the visit's field_stars is fitted in the first
pass's deep frame (soss_field_stars.py) and subtracted in the second pass's part 2, before the 1/f step. Recipe and
sources: extensive_methods.md "NIRISS SOSS"; notes.md "SOSS replica". The part form must run on Python 3.10.
"""

import argparse
import json
import logging
import os
import string
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

DRIVER = Path(__file__).resolve().parent
PAPER = DRIVER.parents[1]
TEMPLATE = DRIVER / "templates" / "SOSS" / "run_DMS.yaml"
OUT = Path("pipeline_outputs_directory")  # exoTEDRF writes here, inside the work folder it is started in
FIELD_STARS_RECORD = "field_stars.json"  # beside the spectra whose neighbouring stars were subtracted
PASSES = ("firstpass", "secondpass")
CRDS_SERVER_URL = "https://jwst-crds.stsci.edu"  # the record's run_DMS.py
ONE_THREAD = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
SKIP_INTEGRATIONS = 1  # the record's create_lcurves.py leaves integration 0 out of the white-light baseline
# Out-of-transit integrations end this long before the predicted first contact or start this long after the last
# one. Ours: it allows for ephemeris error (extensive_methods.md "Reduction settings and their sources", SOSS).
BASELINE_MARGIN_MIN = 15.0
MINUTES_PER_DAY = 1440.0
HOURS_PER_DAY = 24.0
BJD_MINUS_BMJD = 2400000.5
CLEAR = "CLEAR"  # the SOSS science exposure's FILTER; an F277W exposure of the same visit is not reduced
# Step groups in run_stageN's order. A group is one run_stageN call with every other step skipped; steps that pass
# state to the next inside run_stageN stay together (Stage 2 bad pixels and tracing).
STAGE1_STEPS = ["DQInitStep", "SaturationStep", "SuperBiasStep", "RefPixStep", "DarkCurrentStep", "OneOverFStep",
                "LinearityStep", "JumpStep", "RampFitStep", "GainScaleStep"]  # fmt: skip
STAGE2_STEPS = ["AssignWCSStep", "Extract2DStep", "SourceTypeStep", "WaveCorrStep", "FlatFieldStep", "BackgroundStep",
                "OneOverFStep", "BadPixStep", "TracingStep"]  # fmt: skip
GROUPS = {
    "1a": [["DQInitStep"], ["SaturationStep"], ["SuperBiasStep"], ["RefPixStep"], ["DarkCurrentStep"],
           ["OneOverFStep"], ["LinearityStep"], ["JumpStep"]],
    "1b": [["RampFitStep", "GainScaleStep"]],
    "2": [["AssignWCSStep"], ["Extract2DStep"], ["SourceTypeStep"], ["WaveCorrStep"], ["FlatFieldStep"],
          ["BackgroundStep"], ["OneOverFStep"], ["BadPixStep", "TracingStep"]],
}  # fmt: skip
FIRST_PASS_1B = [["RampFitStep"], ["GainScaleStep"]]  # the first pass writes its pixel flags between the two
SAVED_TAG = {"1a": "jump.fits", "1b": "gainscalestep.fits", "2": "badpixstep.fits"}
RESET_LAST_INT = 256  # exoTEDRF stage1.py line 1040: the reset artefact affects only the first 256 integrations
# Full-frame row (1-based) of the background model's first row: the model covers SUBSTRIP256, whose corner is row 1793
# (JDox "NIRISS Detector Subarrays" Table 1; the CRDS SUBSTRIP256 superbias SUBSTRT2). SUBSTRIP96 starts at 1803.
MODEL_FIRST_ROW = 1793
SUBSTRIP256_ROWS = 256
# exoTEDRF step keywords: one background scale on each side of the background's step in brightness.
TWO_SCALES = {"BackgroundStep": {"differential": True}}

log = logging.getLogger("soss_stage123")


# ---- the visit: driver Python ----


def visit_settings(table: dict[str, Any], target: str) -> dict[str, Any]:
    """Merge the scalar keys of [defaults], [defaults.SOSS] and the target's table, later winning.

    Stages 1-3 make both orders at once, so the order sub-tables are not read here.
    """
    if target not in table or target in {"defaults", "excluded"}:
        raise KeyError(f"target {target!r} not in the targets table")
    t = table[target]
    if t.get("mode") != "SOSS":
        raise ValueError(f"{target}: mode {t.get('mode')!r} is not SOSS; this step reduces SOSS visits only")
    s: dict[str, Any] = {}
    for part in (table["defaults"], table["defaults"]["SOSS"], t):
        s.update({k: v for k, v in part.items() if not isinstance(v, dict)})
    s["target"] = target
    return s


def uncal_times(uncal_dir: Path) -> tuple[Any, Any]:
    """Return the start and end times (BMJD_TDB, days) of every integration of the CLEAR exposure, in order."""
    import numpy as np  # noqa: PLC0415  (not needed by the part form)
    from astropy.io import fits  # noqa: PLC0415

    rows: dict[int, tuple[float, float]] = {}
    for f in sorted(uncal_dir.glob("*_nis_uncal.fits")):
        with fits.open(f) as h:
            if h[0].header["FILTER"] != CLEAR:
                continue
            t = h["INT_TIMES"].data
            repeated = set(rows) & set(t["integration_number"].tolist())
            if repeated:
                raise ValueError(
                    f"{f.name}: integration numbers {sorted(repeated)[:5]} already read from another "
                    f"{CLEAR} file in {uncal_dir}; keep one exposure's segments there"
                )
            rows.update(zip(t["integration_number"].tolist(),
                            zip(t["int_start_BJD_TDB"].tolist(), t["int_end_BJD_TDB"].tolist(), strict=True),
                            strict=True))  # fmt: skip
    if not rows:
        raise FileNotFoundError(f"no {CLEAR} *_nis_uncal.fits files in {uncal_dir}")
    numbers = sorted(rows)
    if numbers != list(range(numbers[0], numbers[0] + len(numbers))):
        raise ValueError(f"{uncal_dir}: integration numbers are not contiguous: {numbers[0]}-{numbers[-1]}, "
                         f"{len(numbers)} found")  # fmt: skip
    start, end = (np.array([rows[n][k] for n in numbers]) for k in (0, 1))
    return start, end


def subarray_rows(uncal_dir: Path) -> tuple[int, int]:
    """Return the first full-frame row (1-based, SUBSTRT2) and the row count (SUBSIZE2) of the CLEAR exposure."""
    from astropy.io import fits  # noqa: PLC0415  (not needed by the part form)

    rows = set()
    for f in sorted(uncal_dir.glob("*_nis_uncal.fits")):
        h = fits.getheader(f)
        if h["FILTER"] == CLEAR:
            rows.add((int(h["SUBSTRT2"]), int(h["SUBSIZE2"])))
    if len(rows) != 1:
        raise ValueError(
            f"{uncal_dir}: the {CLEAR} uncal files give subarray rows (SUBSTRT2, SUBSIZE2) "
            f"{sorted(rows)}; one subarray is expected"
        )
    return rows.pop()


def background_for(s: dict[str, Any], uncal_dir: Path, out_dir: Path) -> Path:
    """Return the background model of the visit's subarray: the rows of soss_background_file the subarray reads.

    A SUBSTRIP256 visit gets the model file itself. A SUBSTRIP96 visit gets the model's rows 10-105 (full-frame rows
    1803-1898), saved in out_dir: the CRDS SUBSTRIP96 trace (spectrace_0022) lies 10 rows lower than the SUBSTRIP256
    one (spectrace_0023), as Mayo et al. 2025 App. B.3 find on this visit.
    """
    import numpy as np  # noqa: PLC0415  (not needed by the part form)

    model_file = PAPER / s["soss_background_file"]
    model = np.load(model_file, allow_pickle=False)
    start, size = subarray_rows(uncal_dir)
    first = start - MODEL_FIRST_ROW
    if first < 0 or first + size > model.shape[0]:
        raise ValueError(
            f"{s['target']}: subarray rows {start}-{start + size - 1} lie outside the background model "
            f"{model_file} (full-frame rows {MODEL_FIRST_ROW}-{MODEL_FIRST_ROW + model.shape[0] - 1})"
        )
    if size == model.shape[0]:
        return model_file
    out = out_dir / f"background_rows{first}-{first + size - 1}.npy"
    out.parent.mkdir(parents=True, exist_ok=True)
    np.save(out, model[first : first + size])
    return out


def background_kwargs(n_rows: int) -> dict[str, dict[str, Any]]:
    """Return exoTEDRF's step keywords for the background on a subarray of n_rows rows: two scales on SUBSTRIP256.

    SUBSTRIP96 keeps one scale: starlight fills its area past the step, and exoTEDRF refuses two there.
    """
    return TWO_SCALES if n_rows == SUBSTRIP256_ROWS else {}


def baseline_integrations(s: dict[str, Any], start: Any, end: Any) -> list[int]:
    """Return exoTEDRF's baseline_ints, [n before, -n after], from the target's ephemeris.

    start, end : integration start and end times, BMJD_TDB (days). An integration is out of transit when it ends
    BASELINE_MARGIN_MIN before the predicted first contact, or starts that long after the last. The mid-transit
    time is t0_start_bjd when the target gives one, else the epoch of t0_bjd (period) nearest the visit's middle.
    """
    if "t0_start_bjd" in s:
        tc = s["t0_start_bjd"] - BJD_MINUS_BMJD
    else:
        t0 = s["t0_bjd"] - BJD_MINUS_BMJD
        tc = t0 + round((0.5 * (start[0] + end[-1]) - t0) / s["period"]) * s["period"]
    half, margin = 0.5 * s["t14_h"] / HOURS_PER_DAY, BASELINE_MARGIN_MIN / MINUTES_PER_DAY
    n_before = int((end < tc - half - margin).sum())
    n_after = int((start > tc + half + margin).sum())
    log.info("%s: mid-transit %.5f BMJD, contacts %.5f-%.5f, margin %.0f min: %d integrations before, %d after, of %d",
             s["target"], tc, tc - half, tc + half, BASELINE_MARGIN_MIN, n_before, n_after, start.size)  # fmt: skip
    if n_before == 0 or n_after == 0:
        raise ValueError(f"{s['target']}: {n_before} out-of-transit integrations before and {n_after} after the "
                         f"transit predicted at {tc:.5f} BMJD; check the ephemeris (t0_bjd, period, t14_h, "
                         f"t0_start_bjd)")  # fmt: skip
    return [n_before, -n_after]


def yaml_values(s: dict[str, Any], uncal_dir: Path, baseline: list[int], products: dict[str, Any],
                background: Path) -> dict[str, str]:  # fmt: skip
    """Return the template's placeholder values for one pass; products holds the three first-pass inputs or None.

    background is the model of the visit's subarray (background_for).
    """
    crds = os.environ.get("CRDS_PATH")
    if not crds:
        raise OSError("CRDS_PATH is not set: launch through run_queue.py, which sets the CRDS cache")

    def quoted(value: Any) -> str:
        return "None" if value is None else f"'{value}'"

    flags = products["outlier_maps"]
    return {"crds_cache_path": quoted(crds), "input_dir": quoted(f"{uncal_dir}/"),
            "soss_background_file": quoted(background),
            "background_kwargs": json.dumps(background_kwargs(subarray_rows(uncal_dir)[1])),
            "soss_timeseries": quoted(products["soss_timeseries"]), "centroids": quoted(products["centroids"]),
            "outlier_maps": "None" if flags is None else json.dumps([str(f) for f in flags]),
            "baseline_ints": json.dumps(baseline), "st_teff": str(s["teff"]), "st_logg": str(s["logg"]),
            "st_met": str(s["feh"]), "planet_letter": quoted(s["planet"][-1])}  # fmt: skip


def render_yaml(values: dict[str, str], out: Path) -> Path:
    """Fill the SOSS template; a placeholder with no value is an error (string.Template.substitute)."""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(string.Template(TEMPLATE.read_text()).substitute(values))
    return out


def white_light_estimate(spectra: Path, baseline_ints: list[int]) -> Any:
    """Return order 1 summed over every column, divided by its mean over the out-of-transit integrations.

    The record's first-pass rule (Reduction/first_run/make_lcurves.ipynb with create_lcurves.py): the baseline is
    every integration but the first and those from baseline_ints[0] to baseline_ints[1].
    """
    import numpy as np  # noqa: PLC0415  (not needed by the part form)
    from astropy.io import fits  # noqa: PLC0415

    white = np.nansum(np.asarray(fits.getdata(spectra, "Flux O1"), dtype=float), axis=1)
    out_of_transit = np.ones(white.size, dtype=bool)
    out_of_transit[:SKIP_INTEGRATIONS] = False
    out_of_transit[baseline_ints[0] : baseline_ints[1]] = False
    return white / np.nanmean(white[out_of_transit])


def fit_field_stars(s: dict[str, Any], stage2: Path, out: Path) -> Path:
    """Fit the visit's listed stars in the first pass's deep frame; save their light and the fits' record in out."""
    import numpy as np  # noqa: PLC0415  (not needed by the part form)
    from astropy.io import fits  # noqa: PLC0415
    from soss_field_stars import model_field_stars, read_centroids  # noqa: PLC0415  (the driver's Python only)

    image, records = model_field_stars(
        np.asarray(fits.getdata(one("*_deepframe.fits", stage2), "Interpolated"), dtype=float),
        read_centroids(one("*_centroids.csv", stage2)),
        Path(os.environ["CRDS_PATH"]) / "references" / "jwst" / "niriss" / s["soss_spectrace_file"],
        s["field_stars"],
        s["teff"],
    )
    np.savez(out, image=image, records=json.dumps(records))
    return out


def one(pattern: str, folder: Path) -> Path:
    """Return the single file in folder matching pattern."""
    found = sorted(folder.glob(pattern))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one {pattern} in {folder}, found {[f.name for f in found]}")
    return found[0]


def start(cmd: list[str], env: dict[str, str], logfile: Path, cpu: int | None = None) -> subprocess.Popen:
    """Start one part as its own process, its output appended to logfile."""
    prefix = ["taskset", "-c", str(cpu)] if cpu is not None else []
    with logfile.open("a") as f:
        return subprocess.Popen(prefix + cmd, stdout=f, stderr=subprocess.STDOUT, env=env)


def run_pass(name: str, yaml: Path, work: Path, first_pass: bool, part_cmd: list[str], env: dict[str, str],
             logs: Path, field_stars: Path | None) -> Path:  # fmt: skip
    """Run parts 1a, 1b (one process per segment), 2 and 3 of one pass; return its Stage 3 spectra file.

    The jump files (the ramp fits' input) are deleted after 1b, and the Stage 1 and 2 cubes after Stage 3.
    field_stars is fit_field_stars' file, whose light part 2 subtracts (reduce_cubes); None subtracts nothing. The
    record of the fits ends up beside the spectra.
    """
    cpus = sorted(os.sched_getaffinity(0))
    work.mkdir(parents=True, exist_ok=True)
    extra = ["--first-pass"] if first_pass else []

    def wait(procs: list[subprocess.Popen], part: str) -> None:
        bad = [p.args for p in procs if p.wait() != 0]
        if bad:
            raise RuntimeError(f"{name} part {part} failed: {bad}; see {logs}")
        log.info("%s part %s done", name, part)

    base = [*part_cmd, str(yaml)]
    wait([start([*base, "1a", str(work)], env, logs / f"soss_{name}_1a.log")], "1a")
    jumps = sorted((work / OUT / "Stage1").glob("*jump.fits"))  # one per segment of the CLEAR exposure
    if not jumps:
        raise RuntimeError(f"{name}: part 1a wrote no jump file; see {logs}")
    wait([start([*base, "1b", str(work), "--jump", str(j), *extra], env, logs / f"soss_{name}_1b_{k}.log",
                cpus[k % len(cpus)]) for k, j in enumerate(jumps)], "1b")  # fmt: skip
    flags = list((work / OUT / "Stage1").glob("*pixelflags.fits"))
    if first_pass and len(flags) != len(jumps):
        raise RuntimeError(f"{name}: part 1b wrote {len(flags)} pixel-flag files for {len(jumps)} segments")
    for j in jumps:
        j.unlink()
    stars = [] if field_stars is None else ["--field-stars", str(field_stars.resolve())]
    wait([start([*base, "2", str(work), *extra, *stars], env, logs / f"soss_{name}_2.log")], "2")
    centroids = [] if not first_pass else ["--stage3-centroids", str(one("*_centroids.csv", work / OUT / "Stage2"))]
    wait([start([*base, "3", str(work), *centroids], env, logs / f"soss_{name}_3.log")], "3")
    cubes = [*(work / OUT / "Stage1").glob("*gainscalestep.fits"), *(work / OUT / "Stage2").glob("*badpixstep.fits")]
    for cube in cubes:
        cube.unlink()
    if field_stars is not None:
        (work / OUT / "Stage2" / FIELD_STARS_RECORD).replace(work / OUT / "Stage3" / FIELD_STARS_RECORD)
    return one("*_box_spectra_fullres.fits", work / OUT / "Stage3")


def run_visit(target: str, table: dict[str, Any], topdir: Path, exotedrf_python: str) -> None:
    """Run both passes of one SOSS visit from its uncal folder, then write the Eureka!-format Stage 3 of each order."""
    import numpy as np  # noqa: PLC0415
    from soss_field_stars import check_star  # noqa: PLC0415  (the driver's Python only)

    s = visit_settings(table, target)
    uncal_dir = topdir / s["uncal_dir"]
    work, logs, ecf = topdir / "exotedrf", topdir / "logs", topdir / "ecf" / "soss"
    if work.exists():
        raise FileExistsError(f"earlier exoTEDRF output in {work} would mix with this run's; move it aside first")
    baseline = baseline_integrations(s, *uncal_times(uncal_dir))
    background = background_for(s, uncal_dir, ecf)
    for star in s["field_stars"]:
        check_star(star, subarray_rows(uncal_dir)[1])
    logs.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, **ONE_THREAD, CRDS_CONTEXT=s["crds_context"], CRDS_SERVER_URL=CRDS_SERVER_URL,
               MPLBACKEND="Agg")  # fmt: skip
    part_cmd = [exotedrf_python, "-E", "-s", str(Path(__file__).resolve()), "part"]
    products: dict[str, Any] = {"soss_timeseries": None, "outlier_maps": None, "centroids": None}
    field_stars = None
    for name in PASSES:
        t0 = time.time()
        yaml = render_yaml(yaml_values(s, uncal_dir, baseline, products, background), ecf / f"{name}.yaml")
        spectra = run_pass(name, yaml, work / name, name == "firstpass", part_cmd, env, logs, field_stars)
        log.info("%s done in %.0f s: %s", name, time.time() - t0, spectra)
        if name == "firstpass":
            out = work / name
            lc = out / "white_lcurve_order1.npy"
            np.save(lc, white_light_estimate(spectra, baseline))
            flags = sorted((out / OUT / "Stage1").glob("*pixelflags.fits"))
            products = {"soss_timeseries": lc, "outlier_maps": flags,
                        "centroids": one("*_centroids.csv", out / OUT / "Stage2")}  # fmt: skip
            if s["field_stars"]:
                field_stars = fit_field_stars(s, out / OUT / "Stage2", work / "field_stars.npz")
    from soss_to_specdata import convert_visit  # noqa: PLC0415  (the driver's Python only)

    convert_visit(
        spectra,
        topdir,
        target,
        s["stage3_revision"],
        sorted(k for k, v in table[target].items() if isinstance(v, dict)),
        logs / f"soss_{PASSES[-1]}_3.log",
    )


# ---- one part: exoTEDRF Python ----


def stage_kwargs(stage: int, c: dict[str, Any]) -> dict[str, Any]:
    """Return the keyword arguments of run_stageN as the record's run_DMS.py builds them (lines 86-167).

    save_results is False in Stages 1 and 2: the parts save what the next part reads themselves.
    """

    def skips(steps: list[str], oof_key: str) -> list[str]:
        return ["OneOverFStep" if s == oof_key else s for s in steps if c[s] == "skip"]

    common = {"mode": c["observing_mode"], "soss_background_model": c["soss_background_file"],
              "baseline_ints": c["baseline_ints"], "oof_method": c["oof_method"], "save_results": False,
              "soss_timeseries": c["soss_timeseries"], "pixel_masks": c["outlier_maps"], "force_redo": c["force_redo"],
              "output_tag": c["output_tag"], "do_plot": c["do_plots"], "centroids": c["centroids"],
              "soss_inner_mask_width": c["soss_inner_mask_width"], "soss_outer_mask_width": c["soss_outer_mask_width"],
              "nirspec_mask_width": c["nirspec_mask_width"], "soss_timeseries_o2": c["soss_timeseries_o2"]}  # fmt: skip
    if stage == 1:
        steps = [s if s != "OneOverFStep" else "OneOverFStep_grp" for s in STAGE1_STEPS]
        return {**common, "flag_up_ramp": c["flag_up_ramp"], "rejection_threshold": c["jump_threshold"],
                "flag_in_time": c["flag_in_time"], "time_rejection_threshold": c["time_jump_threshold"],
                "skip_steps": skips(steps, "OneOverFStep_grp"), **c["stage1_kwargs"]}  # fmt: skip
    if stage == 2:
        steps = [s if s != "OneOverFStep" else "OneOverFStep_int" for s in STAGE2_STEPS]
        return {**common, "space_thresh": c["space_outlier_threshold"], "time_thresh": c["time_outlier_threshold"],
                "calculate_stability": c["calculate_stability"], "pca_components": c["pca_components"],
                "smoothing_scale": c["smoothing_scale"], "skip_steps": skips(steps, "OneOverFStep_int"),
                "generate_lc": c["generate_lc"], "generate_order0_mask": c["generate_order0_mask"],
                "f277w": c["f277w"], **c["stage2_kwargs"]}  # fmt: skip
    return {"save_results": True, "force_redo": c["force_redo"], "extract_method": c["extract_method"],
            "soss_specprofile": c["soss_specprofile"], "centroids": c["centroids"],
            "extract_width": c["extract_width"], "st_teff": c["st_teff"], "st_logg": c["st_logg"],
            "st_met": c["st_met"], "planet_letter": c["planet_letter"], "output_tag": c["output_tag"],
            "do_plot": c["do_plots"], **c["stage3_kwargs"]}  # fmt: skip


def stage_function(stage: int) -> Any:
    """Import and return exoTEDRF's run_stage1, run_stage2 or run_stage3."""
    if stage == 1:
        from exotedrf.stage1 import run_stage1  # noqa: PLC0415

        return run_stage1
    if stage == 2:
        from exotedrf.stage2 import run_stage2  # noqa: PLC0415

        return run_stage2
    from exotedrf.stage3 import run_stage3  # noqa: PLC0415

    return run_stage3


def check_signature(fn: Any, kwargs: dict[str, Any]) -> None:
    """Refuse a keyword that fn would drop without a word, as its **kwargs takes a misspelt one.

    A keyword must be a named parameter of fn. The one exception is BackgroundStep: run_stage1 and run_stage2 read
    that step's own keywords out of their **kwargs, so those are checked against the step's parameters instead.
    """
    import inspect  # noqa: PLC0415

    unknown = sorted(set(kwargs) - (set(inspect.signature(fn).parameters) - {"kwargs"}))
    if "BackgroundStep" in unknown and fn.__name__ in {"run_stage1", "run_stage2"}:
        unknown.remove("BackgroundStep")
        from exotedrf.stage2 import backgroundstep  # noqa: PLC0415

        unknown += sorted(set(kwargs["BackgroundStep"]) - set(inspect.signature(backgroundstep).parameters))
    if unknown:
        raise TypeError(f"{fn.__name__} has no parameter {unknown}: check stage_kwargs against exoTEDRF 2.0.0")


def no_multiprocessing_locks() -> None:
    """Keep stcal's ramp fit and tqdm from creating multiprocessing semaphores (shared memory) in this process.

    stcal turns exoTEDRF's maximum_cores='quarter' into cpu_count() // 4 pool workers; with cpu_count 1 it takes
    its single-process path, which gives bitwise the same slopes (notes.md "SOSS replica"). A thread lock replaces
    tqdm's multiprocessing RLock.
    """
    import threading  # noqa: PLC0415

    import tqdm  # noqa: PLC0415
    from stcal.ramp_fitting import ols_fit  # noqa: PLC0415

    ols_fit.cpu_count = lambda: 1
    tqdm.tqdm.set_lock(threading.RLock())


def run_groups(stage: int, groups: list[list[str]], results: list[Any], kwargs: dict[str, Any]) -> list[Any]:
    """Run each step group as one run_stageN call with every other step skipped."""
    fn = stage_function(stage)
    every = STAGE1_STEPS if stage == 1 else STAGE2_STEPS
    yaml_skips = set(kwargs["skip_steps"])
    for group in groups:
        if set(group) <= yaml_skips:
            log.info("group %s: skipped by the yaml", group)
            continue
        t0 = time.perf_counter()
        results = fn(results, **{**kwargs, "skip_steps": [s for s in every if s not in group or s in yaml_skips]})
        log.info("group %s: %.1f s", "+".join(group), time.perf_counter() - t0)
    return results


def save_models(results: list[Any], stage_dir: Path, tag: str) -> None:
    """Save each segment's model as <exoTEDRF file root><tag>, the name exoTEDRF gives that step's file."""
    from exotedrf.utils import get_filename_root  # noqa: PLC0415

    stage_dir.mkdir(parents=True, exist_ok=True)
    for root, model in zip(get_filename_root(results), results, strict=True):
        model.save(str(stage_dir / f"{root}{tag}"))


def open_ramps(uncal: list[str]) -> list[Any]:
    """Open each uncal file as a RampModel, SCI as float32 (exact for the uint16 counts).

    exoTEDRF 2.0.0 opens a path as a uint16 Level1bModel, and jwst 1.12.5's SuperBias then fails on the files MAST
    serves now (errors_found.md item 15); jwst's own Detector1Pipeline opens a path as a RampModel, as here.
    """
    from jwst import datamodels  # noqa: PLC0415

    return [datamodels.RampModel(f) for f in uncal]


def write_pixelflags(results: list[Any], stage_dir: Path) -> None:
    """Write <root>pixelflags.fits from each model's DQ with exoTEDRF 2.0.0's rule (stage1.py lines 1026-1056).

    DQ != 0 becomes 1, and for NIRISS the reset-artefact rows of the first 256 integrations are set, as exoTEDRF
    writes them when save_results is True. Works on a copy: the model passed on is unchanged.
    """
    import numpy as np  # noqa: PLC0415
    from astropy.io import fits  # noqa: PLC0415
    from exotedrf.utils import get_filename_root  # noqa: PLC0415

    for root, res in zip(get_filename_root(results), results, strict=True):
        flags = np.array(res.dq, copy=True)
        flags[flags != 0] = 1
        if res.meta.instrument.name == "NIRISS":
            int_start = res.meta.exposure.integration_start
            int_end = min(res.meta.exposure.integration_end, RESET_LAST_INT)
            if int_start < RESET_LAST_INT - 1:
                for j, jj in enumerate(range(int_start, int_end)):
                    flags[j, max(256 - (jj + 3), 0) : min(258 - jj, 256), :] = 1
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(flags)]).writeto(stage_dir / f"{root}pixelflags.fits")


def subtract_field_stars(models: list[Any], image: Any) -> None:
    """Take the stars' light, one image [ny, nx] in DN/s, off every integration of each segment's cube."""
    for model in models:
        if model.data.shape[1:] != image.shape:
            raise ValueError(f"frames of {model.data.shape[1:]} pixels and a field stars' image of {image.shape}")
        model.data = model.data - image.astype(model.data.dtype)


def reduce_cubes(inputs: list[Any], image: Any, kwargs: dict[str, Any]) -> list[Any]:
    """Run Stage 2 up to and with the 1/f step, with the field stars' light (None: no star) subtracted before that step.

    The 1/f step subtracts from each integration the median frame times the white light curve. A star of constant light
    s leaves s (1 - light curve) there, which the column medians take for noise and subtract from the target in
    transit. With the star gone the step also puts right what the same step did at the group level.
    """
    first = GROUPS["2"].index(["OneOverFStep"])
    results = run_groups(2, GROUPS["2"][:first], inputs, kwargs)
    if image is not None:
        subtract_field_stars(results, image)
    return run_groups(2, GROUPS["2"][first:-1], results, kwargs)


def check_phoenix() -> None:
    """Refuse an empty PHOENIX model file: a failed download leaves one, and exoTEDRF then treats it as present."""
    empty = [p.name for p in (OUT / "Stage3" / "phoenix_models").glob("*.fits") if p.stat().st_size == 0]
    if empty:
        raise OSError(f"empty PHOENIX files {empty} in {OUT / 'Stage3' / 'phoenix_models'}: delete them and rerun")


def part_main(args: argparse.Namespace) -> None:
    """Run one part in the work folder and save what the next part reads."""
    from exotedrf.utils import parse_config, unpack_input_dir  # noqa: PLC0415

    c = parse_config(str(args.yaml))
    if args.stage3_centroids is not None:
        if args.part != "3" or c["centroids"] is not None:
            raise ValueError("--stage3-centroids is only for part 3 with centroids None in the yaml")
        c = {**c, "centroids": str(args.stage3_centroids.resolve())}
    if args.part == "3" and c["centroids"] is None:
        raise ValueError("box extraction needs centroids (exoTEDRF stage3.py line 206): pass --stage3-centroids")
    if (args.part == "1b") != (args.jump is not None):
        raise ValueError("--jump FILE is given with part 1b and only then")
    if args.field_stars is not None and args.part != "2":
        raise ValueError("--field-stars NPZ is only for part 2")
    stage = {"1a": 1, "1b": 1, "2": 2, "3": 3}[args.part]
    kwargs = stage_kwargs(stage, c)
    check_signature(stage_function(stage), kwargs)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work_dir)
    no_multiprocessing_locks()
    if args.part == "1a":
        uncal = unpack_input_dir(c["input_dir"], mode=c["observing_mode"], filetag=c["input_filetag"],
                                 filter_detector=c["filter_detector"])  # fmt: skip
        uncal = [str(f) for f in uncal]
        save_models(run_groups(1, GROUPS["1a"], open_ramps(uncal), kwargs), OUT / "Stage1", SAVED_TAG["1a"])
    elif args.part == "1b":
        results = [str(args.jump.resolve())]
        if args.first_pass:
            results = run_groups(1, FIRST_PASS_1B[:1], results, kwargs)
            write_pixelflags(results, OUT / "Stage1")
        groups = FIRST_PASS_1B[1:] if args.first_pass else GROUPS["1b"]
        save_models(run_groups(1, groups, results, kwargs), OUT / "Stage1", SAVED_TAG["1b"])
    elif args.part == "2":
        inputs = [str(p) for p in sorted((OUT / "Stage1").glob("*gainscalestep.fits"))]
        image = None
        if args.field_stars is not None:
            import numpy as np  # noqa: PLC0415

            with np.load(args.field_stars, allow_pickle=False) as stars:
                image, records = stars["image"], str(stars["records"])
        results = reduce_cubes(inputs, image, kwargs)
        if image is not None:
            (OUT / "Stage2" / FIELD_STARS_RECORD).write_text(records + "\n")
            log.info("subtracted the light of the field stars %s", records)
        # The first pass saves what the second reads: exoTEDRF writes the centroids only when save_results is True.
        last = {**kwargs, "save_results": True} if args.first_pass else kwargs
        results = run_groups(2, GROUPS["2"][-1:], results, last)
        if not args.first_pass:
            save_models(results, OUT / "Stage2", SAVED_TAG["2"])
    else:
        check_phoenix()
        inputs = [str(p) for p in sorted((OUT / "Stage2").glob("*badpixstep.fits"))]
        stage_function(3)(inputs, **kwargs)
        check_phoenix()
    log.info("PART_%s_COMPLETE", args.part)


def main() -> None:
    """Parse the command line and run a visit or one part."""
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s", force=True)
    if len(sys.argv) > 1 and sys.argv[1] == "part":
        p = argparse.ArgumentParser(description="one exoTEDRF part of a SOSS pass")
        p.add_argument("yaml", type=Path)
        p.add_argument("part", choices=["1a", "1b", "2", "3"])
        p.add_argument("work_dir", type=Path)
        p.add_argument("--jump", type=Path, help="the segment's jump file (part 1b)")
        p.add_argument("--first-pass", action="store_true", help="also write the products the second pass reads")
        p.add_argument("--stage3-centroids", type=Path, help="centroids for part 3 when the yaml has None")
        p.add_argument("--field-stars", type=Path, help="the neighbouring stars' light, subtracted in part 2")
        part_main(p.parse_args(sys.argv[2:]))
        return
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("target")
    p.add_argument("--exotedrf-python", required=True, help="the exoTEDRF 2.0.0 interpreter")
    p.add_argument("--targets", type=Path, default=DRIVER / "targets.toml")
    p.add_argument("--topdir", type=Path, help="the target's product folder (default: the driver's)")
    a = p.parse_args()
    import tomllib  # noqa: PLC0415  (Python 3.11+: the driver's Python, not the part form's)

    from reduce import topdir_of  # noqa: PLC0415

    with a.targets.open("rb") as f:
        table = tomllib.load(f)
    run_visit(a.target, table, a.topdir if a.topdir is not None else topdir_of(a.target), a.exotedrf_python)


if __name__ == "__main__":
    main()
