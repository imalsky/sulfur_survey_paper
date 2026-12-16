"""Run one part of the lean replica of the Heinke et al. 2026 HAT-P-12b NIRISS SOSS reduction (Zenodo 19356398).

usage: python -E -s run_replica.py CONFIG PART --work-dir DIR [--dry-run] [--record-yaml PATH]

PART is 1a (Stage 1 to the jump step, all segments in one process), 1b-seg00N (ramp fit and gain scale of one
segment), 2 or 3. Our own runner, written after reading the record's Reduction/run_DMS.py (never imported or run): it
builds the same keyword arguments from the same yaml keys and calls the installed exoTEDRF 2.0.0 run_stage1/2/3 once
per step group, passing the models on in memory, so each group is timed. One record key changes: save_results is
False in Stages 1 and 2 (disk); the runner saves only what the next part reads (jump, gainscale, badpix files).
Launched by run_replica.sh. It refuses unless the CRDS environment is the record's, every yaml path exists, there are
three input segments, every keyword is a named argument of run_stageN, no PHOENIX file is empty, and the part's new
files leave HOME_FLOOR_GB free in the home quota. --dry-run checks and prints; --record-yaml diffs the yaml.
"""

import argparse
import inspect
import logging
import os
import shutil
import subprocess
import sys
import threading
import time
from collections.abc import Callable
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Relative to --work-dir, which main() enters before anything reads it: exoTEDRF writes to this folder of the
# current directory, as the record's run did from its own folder.
OUT = Path("pipeline_outputs_directory")
HOME_FLOOR_GB = 60.0  # GB that must stay free in the home quota (machine rule)
CRDS_CONTEXT = "jwst_1293.pmap"  # forced by the record's run_DMS.py line 23
CRDS_SERVER_URL = "https://jwst-crds.stsci.edu"  # record's run_DMS.py line 36
PATH_KEYS = {"crds_cache_path", "input_dir", "soss_background_file", "soss_timeseries", "outlier_maps", "centroids"}
SEGMENTS = ("seg001", "seg002", "seg003")
GB = 1e9
RAMP_BYTES = 4 + 1 + 4  # a saved RampModel: SCI float32, GROUPDQ uint8, ERR float32 per sample
CUBE_BYTES = 6 * 4  # a saved CubeModel, upper bound: SCI, ERR, DQ and three variances per pixel
STAGE3_BYTES = 0.2 * GB  # the spectra file (29 MB in the record) and the PHOENIX models
# Step groups in run_stageN's order. A group is one run_stageN call with every other step skipped; steps that pass
# state to the next inside run_stageN stay together (Stage 1 background and 1/f; Stage 2 bad pixels and tracing).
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
SAVED_TAG = {"1a": "jump.fits", "1b": "gainscalestep.fits", "2": "badpixstep.fits"}

log = logging.getLogger("run_replica")


def check_crds_env(config: dict[str, Any]) -> None:
    """Refuse unless CRDS_CONTEXT, CRDS_PATH and CRDS_SERVER_URL are the record's values."""
    want = {"CRDS_CONTEXT": CRDS_CONTEXT, "CRDS_PATH": config["crds_cache_path"], "CRDS_SERVER_URL": CRDS_SERVER_URL}
    bad = {k: os.environ.get(k) for k, v in want.items() if os.environ.get(k) != v}
    if bad:
        raise SystemExit(f"CRDS environment {bad} differs from {want}: launch through run_replica.sh")


def check_paths(config: dict[str, Any]) -> None:
    """Refuse unless every file or folder the yaml names exists."""
    paths = [config["input_dir"], config["soss_background_file"], config["soss_timeseries"], config["centroids"]]
    paths += list(config["outlier_maps"])
    missing = [p for p in paths if not Path(p).exists()]
    if missing:
        raise SystemExit(f"yaml paths missing: {missing}. Fix run_DMS_replica.yaml or download the inputs first")


def diff_record(config: dict[str, Any], record_yaml: Path) -> None:
    """Print each key whose parsed value differs from the record's yaml; refuse unless they are exactly PATH_KEYS."""
    from exotedrf.utils import parse_config  # noqa: PLC0415  (heavy import, only after argument parsing)

    record = parse_config(str(record_yaml))
    if set(record) != set(config):
        raise SystemExit(f"key sets differ: {set(record) ^ set(config)}")
    changed = {k for k in record if record[k] != config[k]}
    for k in sorted(changed):
        log.info("changed key %s: record %r -> replica %r", k, record[k], config[k])
    if changed != PATH_KEYS:
        raise SystemExit(f"changed keys {sorted(changed)} are not the path keys {sorted(PATH_KEYS)}")
    log.info("yaml check: %d keys, only the %d path keys differ from the record", len(config), len(changed))


def part_inputs(part: str, config: dict[str, Any]) -> list[str]:
    """Return the segment files a part reads: uncal (1a), one jump file (1b), gainscale (2) or badpix files (3)."""
    if part == "1a":
        from exotedrf.utils import unpack_input_dir  # noqa: PLC0415

        files = [str(f) for f in unpack_input_dir(config["input_dir"], mode=config["observing_mode"],
                                                   filetag=config["input_filetag"],
                                                   filter_detector=config["filter_detector"])]  # fmt: skip
        want = len(SEGMENTS)
    elif part.startswith("1b-"):
        files, want = sorted(str(p) for p in (OUT / "Stage1").glob(f"*-{part[3:]}_*jump.fits")), 1
    else:
        tag = "Stage1/*gainscalestep.fits" if part == "2" else "Stage2/*badpixstep.fits"
        files, want = sorted(str(p) for p in OUT.glob(tag)), len(SEGMENTS)
    if len(files) != want:
        raise SystemExit(f"part {part}: found input files {files}, expected {want}")
    return files


def exposure_shape(uncal_dir: Path) -> tuple[int, int, int, int]:
    """Return (integrations summed over segments, groups, rows, columns) from the uncal SCI headers."""
    from astropy.io import fits  # noqa: PLC0415

    nint, shape = 0, None
    for f in sorted(uncal_dir.glob("*_nis_uncal.fits")):
        h = fits.getheader(f, "SCI")
        nint += h["NAXIS4"]
        shape = (h["NAXIS3"], h["NAXIS2"], h["NAXIS1"])
    if shape is None:
        raise SystemExit(f"no uncal files in {uncal_dir}")
    return (nint, *shape)


def part_bytes(part: str, uncal_dir: Path) -> float:
    """Estimate the bytes a part saves: jump files (1a), one gainscale file (1b), badpix files (2), spectra (3)."""
    nint, ngroup, ny, nx = exposure_shape(uncal_dir)
    if part == "1a":
        return RAMP_BYTES * nint * ngroup * ny * nx
    if part.startswith("1b-"):
        return CUBE_BYTES * nint * ny * nx / len(SEGMENTS)
    return CUBE_BYTES * nint * ny * nx if part == "2" else STAGE3_BYTES


def home_free_bytes() -> float:
    """Return the free bytes of the home quota, from `quota -w` on the filesystem of the home folder."""
    dev = subprocess.run(["df", "--output=source", str(Path.home())], capture_output=True, text=True, check=True)
    device = dev.stdout.split()[-1]
    out = subprocess.run(["quota", "-w"], capture_output=True, text=True, check=False).stdout
    for line in out.splitlines():
        f = line.split()
        if f and f[0] == device:
            return (int(f[3].rstrip("*")) - int(f[1].rstrip("*"))) * 1024.0  # quota -w reports 1 KiB blocks
    raise SystemExit(f"no quota line for {device} in `quota -w`: {out!r}")


def check_disk(part: str, config: dict[str, Any]) -> None:
    """Refuse when the part's new files would leave less than HOME_FLOOR_GB free in the home quota."""
    free, need = home_free_bytes(), part_bytes(part, Path(config["input_dir"]))
    log.info("disk: home quota has %.1f GB free, part %s writes about %.1f GB, floor %.0f GB",
             free / GB, part, need / GB, HOME_FLOOR_GB)  # fmt: skip
    if free - need < HOME_FLOOR_GB * GB:
        raise SystemExit(f"part {part} needs about {need / GB:.1f} GB but only {free / GB:.1f} GB is free and "
                         f"{HOME_FLOOR_GB:.0f} GB must stay free: free space first")  # fmt: skip


def save_config_copy(config_file: Path) -> None:
    """Copy the yaml into pipeline_outputs_directory/config_files with the run time appended, as the record does."""
    dest_dir = OUT / "config_files"
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest, i = dest_dir / config_file.name, 0
    while dest.exists():
        i += 1
        dest = dest_dir / f"{config_file.stem}_{i}.yaml"
    shutil.copy(config_file, dest)
    with dest.open("a") as f:
        f.write(f"\nRun at {datetime.now(timezone.utc).isoformat(sep=' ', timespec='minutes')}.")  # noqa: UP017  (Python 3.10)


def skip_list(config: dict[str, Any], steps: list[str], oof_key: str) -> list[str]:
    """Return the steps the yaml marks 'skip', with the yaml's 1/f key mapped to the step name OneOverFStep."""
    return ["OneOverFStep" if s == oof_key else s for s in steps if config[s] == "skip"]


def stage_kwargs(stage: int, config: dict[str, Any]) -> dict[str, Any]:
    """Return the keyword arguments of run_stageN exactly as the record's run_DMS.py builds them (lines 86-167)."""
    c = config
    if stage == 1:
        steps = [s if s != "OneOverFStep" else "OneOverFStep_grp" for s in STAGE1_STEPS]
        return {"mode": c["observing_mode"], "soss_background_model": c["soss_background_file"],
                "baseline_ints": c["baseline_ints"], "oof_method": c["oof_method"],
                "soss_timeseries": c["soss_timeseries"], "soss_timeseries_o2": c["soss_timeseries_o2"],
                "save_results": c["save_results"], "pixel_masks": c["outlier_maps"], "force_redo": c["force_redo"],
                "flag_up_ramp": c["flag_up_ramp"], "rejection_threshold": c["jump_threshold"],
                "flag_in_time": c["flag_in_time"], "time_rejection_threshold": c["time_jump_threshold"],
                "output_tag": c["output_tag"], "skip_steps": skip_list(c, steps, "OneOverFStep_grp"),
                "do_plot": c["do_plots"], "soss_inner_mask_width": c["soss_inner_mask_width"],
                "soss_outer_mask_width": c["soss_outer_mask_width"], "nirspec_mask_width": c["nirspec_mask_width"],
                "centroids": c["centroids"], **c["stage1_kwargs"]}  # fmt: skip
    if stage == 2:
        steps = [s if s != "OneOverFStep" else "OneOverFStep_int" for s in STAGE2_STEPS]
        return {"mode": c["observing_mode"], "soss_background_model": c["soss_background_file"],
                "baseline_ints": c["baseline_ints"], "save_results": c["save_results"], "force_redo": c["force_redo"],
                "space_thresh": c["space_outlier_threshold"], "time_thresh": c["time_outlier_threshold"],
                "calculate_stability": c["calculate_stability"], "pca_components": c["pca_components"],
                "soss_timeseries": c["soss_timeseries"], "soss_timeseries_o2": c["soss_timeseries_o2"],
                "oof_method": c["oof_method"], "output_tag": c["output_tag"], "smoothing_scale": c["smoothing_scale"],
                "skip_steps": skip_list(c, steps, "OneOverFStep_int"), "generate_lc": c["generate_lc"],
                "soss_inner_mask_width": c["soss_inner_mask_width"],
                "soss_outer_mask_width": c["soss_outer_mask_width"], "nirspec_mask_width": c["nirspec_mask_width"],
                "pixel_masks": c["outlier_maps"], "generate_order0_mask": c["generate_order0_mask"],
                "f277w": c["f277w"], "do_plot": c["do_plots"], "centroids": c["centroids"],
                **c["stage2_kwargs"]}  # fmt: skip
    return {"save_results": c["save_results"], "force_redo": c["force_redo"], "extract_method": c["extract_method"],
            "soss_specprofile": c["soss_specprofile"], "centroids": c["centroids"],
            "extract_width": c["extract_width"], "st_teff": c["st_teff"], "st_logg": c["st_logg"],
            "st_met": c["st_met"], "planet_letter": c["planet_letter"], "output_tag": c["output_tag"],
            "do_plot": c["do_plots"], **c["stage3_kwargs"]}  # fmt: skip


def lean(kwargs: dict[str, Any], stage: int) -> dict[str, Any]:
    """Return kwargs with save_results False for Stages 1 and 2 (the one changed record key)."""
    return {**kwargs, "save_results": False} if stage in {1, 2} else kwargs


def stage_function(stage: int) -> Callable[..., Any]:
    """Import and return exoTEDRF's run_stage1, run_stage2 or run_stage3."""
    if stage == 1:
        from exotedrf.stage1 import run_stage1  # noqa: PLC0415

        return run_stage1
    if stage == 2:
        from exotedrf.stage2 import run_stage2  # noqa: PLC0415

        return run_stage2
    from exotedrf.stage3 import run_stage3  # noqa: PLC0415

    return run_stage3


def check_signature(fn: Callable[..., Any], kwargs: dict[str, Any]) -> None:
    """Refuse a keyword that is not a named parameter of fn: its **kwargs would take a misspelt one silently."""
    unknown = sorted(set(kwargs) - (set(inspect.signature(fn).parameters) - {"kwargs"}))
    if unknown:
        raise SystemExit(f"{fn.__name__} has no parameter {unknown}: check stage_kwargs against exoTEDRF 2.0.0")


def check_phoenix() -> None:
    """Refuse an empty PHOENIX model file: a failed wget leaves one, and exoTEDRF then treats it as downloaded."""
    folder = OUT / "Stage3" / "phoenix_models"
    empty = [p.name for p in folder.glob("*.fits") if p.stat().st_size == 0]
    if empty:
        raise SystemExit(f"empty PHOENIX files {empty} in {folder}: delete them and rerun")


def no_multiprocessing_locks() -> None:
    """Keep stcal's ramp fit and tqdm from creating multiprocessing semaphores in this process.

    stcal turns exoTEDRF's maximum_cores='quarter' into cpu_count() // 4 pool workers (ramp_fitting/utils.py
    compute_num_slices); with cpu_count 1 it takes its single-process path. tqdm's default write lock adds a
    multiprocessing RLock (tqdm/std.py create_mp_lock); a thread lock replaces it.
    """
    import tqdm  # noqa: PLC0415
    from stcal.ramp_fitting import ols_fit  # noqa: PLC0415

    ols_fit.cpu_count = lambda: 1
    tqdm.tqdm.set_lock(threading.RLock())


def run_groups(stage: int, groups: list[list[str]], results: list[Any], kwargs: dict[str, Any]) -> list[Any]:
    """Run each step group as one run_stageN call with every other step skipped; log each group's wall time."""
    fn = stage_function(stage)
    every = STAGE1_STEPS if stage == 1 else STAGE2_STEPS
    yaml_skips = set(kwargs["skip_steps"])
    for group in groups:
        if set(group) <= yaml_skips:
            log.info("group %s: skipped by the yaml", group)
            continue
        t0 = time.perf_counter()
        results = fn(results, **{**kwargs, "skip_steps": [s for s in every if s not in group or s in yaml_skips]})
        log.info("TIMING group %s: %.1f s", "+".join(group), time.perf_counter() - t0)
    return results


def save_models(results: list[Any], stage_dir: Path, tag: str) -> None:
    """Save each segment's model as <exoTEDRF file root><tag>, the name exoTEDRF itself gives that step's file."""
    from exotedrf.utils import get_filename_root  # noqa: PLC0415

    stage_dir.mkdir(parents=True, exist_ok=True)
    for root, model in zip(get_filename_root(results), results, strict=True):
        model.save(str(stage_dir / f"{root}{tag}"))
        log.info("saved %s", stage_dir / f"{root}{tag}")


def open_ramps(uncal: list[str]) -> list[Any]:
    """Open each uncal file as a RampModel, which reads SCI as float32 (exact for the uint16 counts).

    exoTEDRF 2.0.0 opens a path with datamodels.open, giving a uint16 Level1bModel; jwst 1.12.5 DQInit wraps it in a
    RampModel that shares the uint16 array, and SuperBias then fails (`output.data -= bias.data`, same_kind cast;
    logs/probe_dtype.log). jwst's own Detector1Pipeline opens a path as RampModel, as done here.
    """
    from jwst import datamodels  # noqa: PLC0415

    models = [datamodels.RampModel(f) for f in uncal]
    for f, m in zip(uncal, models, strict=True):
        log.info("opened %s as RampModel, SCI %s %s", f, m.data.dtype, m.data.shape)
    return models


def run_part(part: str, config: dict[str, Any], inputs: list[str]) -> None:
    """Run one part with the record's keyword arguments and save what the next part reads."""
    stage = 3 if part == "3" else (2 if part == "2" else 1)
    kwargs = lean(stage_kwargs(stage, config), stage)
    if stage == 3:
        t0 = time.perf_counter()
        stage_function(3)(inputs, **kwargs)
        log.info("TIMING group Stage3: %.1f s", time.perf_counter() - t0)
        return
    groups = GROUPS["1b" if part.startswith("1b-") else part]
    results = run_groups(stage, groups, open_ramps(inputs) if part == "1a" else inputs, kwargs)
    key = "1b" if part.startswith("1b-") else part
    save_models(results, OUT / f"Stage{stage}", SAVED_TAG[key])


def check_outputs(part: str) -> None:
    """Refuse unless the part left what the next part reads."""
    if part == "1a":
        for seg in SEGMENTS:
            part_inputs(f"1b-{seg}", {})
    elif part.startswith("1b-"):
        if not list((OUT / "Stage1").glob(f"*-{part[3:]}_*gainscalestep.fits")):
            raise SystemExit(f"part {part}: no gainscale file written")
    elif part == "2":
        part_inputs("3", {})
    else:
        check_phoenix()
        if len(list((OUT / "Stage3").glob("*_box_spectra_fullres.fits"))) != 1:
            raise SystemExit("stage 3: no spectra file written")


def main() -> None:
    """Parse arguments, run the guards, then run one part (or print the plan with --dry-run)."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path)
    parser.add_argument("part", choices=["1a", *[f"1b-{s}" for s in SEGMENTS], "2", "3"])
    parser.add_argument("--work-dir", type=Path, required=True, help="folder the stage outputs are written in")
    parser.add_argument("--dry-run", action="store_true", help="check and print, run nothing")
    parser.add_argument("--record-yaml", type=Path, help="the record's run_DMS.yaml, to diff the parsed keys")
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s", force=True)
    from exotedrf.utils import parse_config  # noqa: PLC0415

    config_file = args.config.resolve()
    config = parse_config(str(config_file))
    if args.record_yaml is not None:
        diff_record(config, args.record_yaml)
    log.info("changed key save_results: record True -> replica False in Stages 1 and 2 (runner); Stage 3 True")
    check_crds_env(config)
    check_paths(config)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work_dir)
    stage = 3 if args.part == "3" else (2 if args.part == "2" else 1)
    kwargs = lean(stage_kwargs(stage, config), stage)
    check_signature(stage_function(stage), kwargs)
    for k, v in kwargs.items():
        log.info("part %s kwarg %s = %r", args.part, k, v)
    if stage == 3:
        check_phoenix()
    check_disk(args.part, config)
    if args.dry_run:
        log.info("dry run: nothing run")
        return
    inputs = part_inputs(args.part, config)
    log.info("part %s inputs %s", args.part, inputs)
    save_config_copy(config_file)
    no_multiprocessing_locks()
    run_part(args.part, config, inputs)
    check_outputs(args.part)
    log.info("PART_%s_COMPLETE", args.part)


if __name__ == "__main__":
    main()
