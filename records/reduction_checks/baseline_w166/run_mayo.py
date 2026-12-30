"""Run one Eureka! stage of WASP-166b with the control files published by Mayo et al. 2025 (Zenodo record 14503925).

usage: run_mayo.py RUN_DIR STAGE ARM [lsq] [KEY=VALUE ...]
  RUN_DIR  holds Stage1/ (for Stage 2) or Stage2/ (for Stage 3): the images to start from
  STAGE    2, 3, 4 or 5
  ARM      shipped (Eureka! 1.4 as released) or both (its two Stage 3 defects repaired, as the survey driver
           does); Stage 2 has no arm and takes "shipped"
  lsq      Stage 5 only: least squares in place of the published nested sampling, which takes about 40 minutes
           a channel here (2000 live points, 132 channels). Output goes to Stage5_ARM_lsq.
  KEY=VALUE  a key of the stage's control file set to another value, for a one-setting test (printed like
           every other change); the key must be in the published file

The files are those of the constant-width reduction (v81), used as they are. Only the keys in CHANGES below are
changed, and each change is printed. Outputs: RUN_DIR/Stage2, Stage3_ARM, Stage4_ARM, Stage5_ARM.
"""

import importlib
import os
import pathlib
import sys

PAPER = pathlib.Path(__file__).resolve().parents[3]
CONTROL = (
    PAPER
    / "records"
    / "published_spectra"
    / "raw"
    / "zenodo_14503925"
    / "unpacked"
    / "Zenodo_WASP-166b_(202504xx)"
    / "2._Data_Reduction"
    / "2.2._NIRSpec"
    / "2.2.3._Constant_width_(0.01797_mic)_bins"
    / "2.2.3.1._Eureka_control_files"
    / "S2_thru_S6_v81"
)
DRIVER = PAPER / "code" / "reduction_pipeline"
LABEL = "wasp166b"
STAGES = {
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
# Keys that change no number: plot levels
NO_EFFECT = {"hide_plots": "True", "isplots_S3": "1", "isplots_S4": "1", "isplots_S5": "1"}
# The paper used Eureka! v0.10, whose Stage 4 has no column-outlier test; 1.4 runs one unless it is switched off.
ADDED = {4: {"mad_sigma": "None"}}


def newest_run(folder: pathlib.Path) -> pathlib.Path:
    """Return the newest stage run folder under folder."""
    runs = sorted(folder.glob("S[0-9]_*"), key=lambda p: p.stat().st_mtime)
    if not runs:
        raise FileNotFoundError(f"no stage run folder under {folder}")
    return runs[-1]


def write_control_file(run: pathlib.Path, stage: int, arm: str, ncpu: int, lsq: bool, tests: dict[str, str]) -> str:
    """Write the published control file of a stage with the listed changes; return its folder."""
    tag = "" if stage == 2 else f"_{arm}"
    before = {2: "Stage1", 3: "Stage2", 4: f"Stage3_{arm}", 5: f"Stage4_{arm}"}[stage]
    if lsq:
        tag += "_lsq"
    changes = dict(
        NO_EFFECT,
        topdir=str(run) + "/",
        outputdir=f"Stage{stage}{tag}/",
        inputdir=before + "/" if stage == 2 else str(newest_run(run / before).relative_to(run)) + "/",
    )
    if stage in (3, 5):
        changes["ncpu"] = str(ncpu)
    if lsq:
        changes["fit_method"] = "[lsq]"
    changes.update(tests)
    seen = set()
    out_dir = run / "ecf" / f"s{stage}{tag}"
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in (CONTROL / f"S{stage}_{LABEL}.ecf").read_text().splitlines():
        body = line.split("#", 1)[0].split()
        if not body or body[0] not in changes:
            lines.append(line)
            continue
        key, old = body[0], " ".join(body[1:])
        seen.add(key)
        if changes[key] != old:
            print(f"S{stage}: {key} {old}  ->  {changes[key]}")
        lines.append(f"{key}    {changes[key]}")
    if missing := set(tests) - seen:
        raise SystemExit(
            f"S{stage}: the published file has no key {sorted(missing)}; a test changes existing keys only"
        )
    for key, value in ADDED.get(stage, {}).items():
        print(f"S{stage}: added {key} {value}")
        lines.append(f"{key}    {value}")
    (out_dir / f"S{stage}_{LABEL}.ecf").write_text("\n".join(lines) + "\n")
    if stage == 5:
        (out_dir / f"S5_{LABEL}_fitpar.epf").write_text((CONTROL / f"S5_{LABEL}_fitpar.epf").read_text())
    return str(out_dir) + "/"


def main() -> None:
    """Run the stage named on the command line."""
    extra = sys.argv[4:]
    lsq = extra[:1] == ["lsq"]
    tests = dict(a.split("=", 1) for a in extra[lsq:] if "=" in a)
    if len(sys.argv) < 4 or sys.argv[3] not in ("shipped", "both") or len(tests) != len(extra) - lsq:
        raise SystemExit(__doc__)
    run, stage, arm = pathlib.Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    if lsq and stage != 5:
        raise SystemExit("lsq applies to Stage 5 only")
    ecf_dir = write_control_file(run, stage, arm, len(os.sched_getaffinity(0)), lsq, tests)
    if stage == 3 and arm == "both":
        sys.path.insert(0, str(DRIVER))
        import reduce

        reduce.repair_gain_map_cut()
        reduce.repair_median_frame_clip()
    module, name = STAGES[stage]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=ecf_dir)


if __name__ == "__main__":
    main()
