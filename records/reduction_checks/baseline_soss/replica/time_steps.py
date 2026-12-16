"""Time the replica's step groups on the throwaway 12+12-integration sample, and test the per-segment ramp fit.

usage: python -E -s time_steps.py CONFIG ACTION --timing-dir DIR [--segments seg001 seg002] [--dest NAME]

ACTION: prepare (slice the record's pixel masks and white light curve to the sample's integrations), stage1a (Stage 1
up to the jump step on both sample segments, saving the jump files), rampfit (ramp fit and gain scale of the named
segments in one process, saved under DIR/out/<dest>), stage2 (on the rampfit 'both' files), stage3, compare (the
seg001 products of 'both' and 'alone' must be bitwise equal). The sample (make_timing_sample.py) holds integrations
1-12 and 87-98; it is for timing and the split test only, never for a result. Each group's time is logged as
"TIMING group <steps>: <s> s". Launched by time_steps.sh with the CRDS environment of run_replica.sh.
"""

import argparse
import logging
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from run_replica import GROUPS, lean, no_multiprocessing_locks, open_ramps, run_groups, save_models, stage_kwargs

# Relative to DIR/out, which main() enters first: exoTEDRF writes to STAGES in the current directory.
OUT = Path()
STAGES = Path("pipeline_outputs_directory")
SAMPLE = {"seg001": slice(0, 12), "seg002": slice(86, 98)}  # 0-based integrations of the exposure in each copy
SAMPLE_BASELINE = [4, -4]  # baseline integrations of the 24-integration sample: the first 4 and the last 4
# TracingStep smooths over int(0.02 * nint) integrations when smoothing_scale is None (stage2.py line 1398): 5 for
# the full 254, 0 for the sample, which median_filter refuses. The sample gets the full run's value.
SAMPLE_SMOOTHING = 5
SPLIT_EXTS = ("SCI", "ERR", "DQ", "VAR_POISSON", "VAR_RNOISE")

log = logging.getLogger("time_steps")


def sample_config(config: dict[str, Any], timing: Path) -> dict[str, Any]:
    """Return the config with the sample's uncal folder, sliced masks and light curve, and baseline."""
    inputs = timing / "inputs"
    masks = [str(inputs / f"pixelflags_{seg}.fits") for seg in SAMPLE]
    return {**config, "input_dir": str(timing / "uncal"), "outlier_maps": masks,
            "soss_timeseries": str(inputs / "white_lcurve_order1.npy"), "baseline_ints": SAMPLE_BASELINE,
            "smoothing_scale": SAMPLE_SMOOTHING}  # fmt: skip


def prepare(config: dict[str, Any], inputs: Path) -> None:
    """Write the record's pixel flags and white light curve restricted to the sample's integrations."""
    from astropy.io import fits  # noqa: PLC0415

    flags = np.concatenate([fits.getdata(f, 1) for f in config["outlier_maps"]])
    lc = np.load(config["soss_timeseries"])
    if len(flags) != len(lc):
        raise SystemExit(f"record flags have {len(flags)} integrations, light curve {len(lc)}")
    inputs.mkdir(parents=True, exist_ok=True)
    for seg, sl in SAMPLE.items():
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(flags[sl])]).writeto(inputs / f"pixelflags_{seg}.fits",
                                                                            overwrite=True)  # fmt: skip
    np.save(inputs / "white_lcurve_order1.npy", np.concatenate([lc[sl] for sl in SAMPLE.values()]))
    log.info("wrote sample inputs to %s", inputs)


def files(folder: Path, tag: str, segments: list[str]) -> list[str]:
    """Return one file per named segment in folder ending with tag; refuse a missing or doubled one."""
    found = [sorted(folder.glob(f"*-{seg}_*{tag}")) for seg in segments]
    if any(len(f) != 1 for f in found):
        raise SystemExit(f"expected one *{tag} per segment {segments} in {folder}, found {found}")
    return [str(f[0]) for f in found]


def run(action: str, config: dict[str, Any], segments: list[str], dest: str) -> None:
    """Run one timing action in the current directory."""
    no_multiprocessing_locks()
    if action == "stage1a":
        from exotedrf.utils import unpack_input_dir  # noqa: PLC0415

        uncal = [str(f) for f in unpack_input_dir(config["input_dir"], mode=config["observing_mode"],
                                                  filetag=config["input_filetag"],
                                                  filter_detector=config["filter_detector"])]  # fmt: skip
        res = run_groups(1, GROUPS["1a"], open_ramps(uncal), lean(stage_kwargs(1, config), 1))
        save_models(res, STAGES / "Stage1", "jump.fits")
    elif action == "rampfit":
        res = run_groups(1, GROUPS["1b"], files(STAGES / "Stage1", "jump.fits", segments),
                         lean(stage_kwargs(1, config), 1))  # fmt: skip
        save_models(res, OUT / dest, "gainscalestep.fits")
    elif action == "stage2":
        res = run_groups(2, GROUPS["2"], files(OUT / "both", "gainscalestep.fits", list(SAMPLE)),
                         lean(stage_kwargs(2, config), 2))  # fmt: skip
        save_models(res, STAGES / "Stage2", "badpixstep.fits")
    elif action == "stage3":
        from exotedrf.stage3 import run_stage3  # noqa: PLC0415

        t0 = time.perf_counter()
        run_stage3(files(STAGES / "Stage2", "badpixstep.fits", list(SAMPLE)), **stage_kwargs(3, config))
        log.info("TIMING group Stage3: %.1f s", time.perf_counter() - t0)


def compare() -> None:
    """Refuse unless seg001's gain-scaled slopes from the two-segment run equal those of seg001 alone, bit for bit."""
    from astropy.io import fits  # noqa: PLC0415

    both, alone = files(OUT / "both", "gainscalestep.fits", ["seg001"])[0], files(OUT / "alone", "gainscalestep.fits",
                                                                                   ["seg001"])[0]  # fmt: skip
    bad = []
    with fits.open(both) as a, fits.open(alone) as b:
        for ext in SPLIT_EXTS:
            x, y = a[ext].data, b[ext].data
            same = x.shape == y.shape and x.dtype == y.dtype and x.tobytes() == y.tobytes()
            log.info("split test %s: shape %s dtype %s bitwise equal %s", ext, x.shape, x.dtype, same)
            bad += [] if same else [ext]
    if bad:
        raise SystemExit(f"SPLIT_TEST_FAILED: {bad} differ between {both} and {alone}")
    log.info("SPLIT_TEST_PASSED: seg001 alone equals seg001 of the two-segment run in %s", list(SPLIT_EXTS))


def main() -> None:
    """Parse arguments and run one action."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config", type=Path)
    parser.add_argument("action", choices=["prepare", "stage1a", "rampfit", "stage2", "stage3", "compare"])
    parser.add_argument("--timing-dir", type=Path, required=True, help="folder holding uncal/, inputs/ and out/")
    parser.add_argument("--segments", nargs="+", default=list(SAMPLE), choices=list(SAMPLE))
    parser.add_argument("--dest", default="both", choices=["both", "alone"])
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s", force=True)
    from exotedrf.utils import parse_config  # noqa: PLC0415

    config = parse_config(str(args.config.resolve()))
    timing = args.timing_dir.resolve()
    (timing / "out").mkdir(parents=True, exist_ok=True)
    os.chdir(timing / "out")
    if args.action == "prepare":
        prepare(config, timing / "inputs")
    elif args.action == "compare":
        compare()
    else:
        run(args.action, sample_config(config, timing), args.segments, args.dest)
    log.info("ACTION_%s_COMPLETE", args.action)


if __name__ == "__main__":
    main()
