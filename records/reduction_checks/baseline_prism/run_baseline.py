"""Run one Eureka! stage of WASP-39b PRISM with the published control files of Zenodo record 17295045.

usage: run_baseline.py RUN_DIR STAGE
  RUN_DIR  holds the record's output of the stage before, in its own folder names (Stage2/, Stage3/S3_.../, ...)
  STAGE    3, 4 or 5

Each published control file is used as it is. Only the keys in the tables below are changed, and each change is
printed. Outputs go to RUN_DIR/Stage<N>_here/.
"""

import importlib
import os
import pathlib
import subprocess
import sys

PAPER = pathlib.Path(__file__).resolve().parents[3]
RECORD = PAPER / "data" / "published_spectra" / "raw" / "zenodo_17295045_WASP-39b_PRISM_Schleich2025" / "unpacked"
LABEL = "wasp39b_nirspec_prism"
LD_DATA = PAPER / "data" / "reduction_reference_files" / "exotic_ld_data"
DRIVER = PAPER / "code" / "reduction_pipeline"
STAGES = {
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
# The record's folder of each stage's input, under RUN_DIR
INPUT = {
    3: "Stage2/",
    4: "Stage3/S3_2024-02-27_wasp39b_nirspec_prism_run1/ap6_bg9/",
    5: "Stage4/S4_2024-02-27_wasp39b_nirspec_prism_run1/ap6_bg9/",
}
# Keys of an older Eureka! that 1.4 names differently: old key -> (new key, {old value: new value})
RENAMED = {
    "compute_ld": ("compute_ld", {"True": "exotic-ld"}),
    "exotic_ld_grid": ("exotic_ld_grid", {"3D": "stagger"}),
}
# Keys that change no number: plots
NO_EFFECT = {"hide_plots": "True", "isplots_S3": "1", "isplots_S4": "1", "isplots_S5": "1"}
# Eureka! 1.4 runs a column-outlier test at Stage 4 that the record's version did not have: switched off here.
ADDED = {4: {"mad_sigma": "None"}}
# The record's stellar parameters (its S4 file), for the limb-darkening grid point
STAR = ("0.01", "5485", "4.453")


def write_control_file(run: pathlib.Path, stage: int, ncpu: int) -> str:
    """Write the published control file of a stage with the listed changes; return its folder."""
    source = RECORD / f"control_files_Stage{stage}" / f"S{stage}_{LABEL}.ecf"
    changes = dict(
        NO_EFFECT, topdir=str(run) + "/", ncpu=str(ncpu), inputdir=INPUT[stage], outputdir=f"Stage{stage}_here/"
    )
    if stage == 4:
        # the record names its own copy of the PRISM throughput file; the one ExoTiC-LD ships for this mode is used
        changes.update(exotic_ld_direc=str(LD_DATA) + "/", exotic_ld_file="None")
    if stage == 5:
        changes["fit_par"] = f"./S5_fit_par_{LABEL}.epf"
    out_dir = run / "ecf" / f"s{stage}"
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = []
    for line in source.read_text().splitlines():
        body = line.split("#", 1)[0].split()
        if not body or body[0] not in set(changes) | set(RENAMED):
            lines.append(line)
            continue
        key, old = body[0], " ".join(body[1:])
        new = changes.get(key, old)
        if key in RENAMED:
            new_key, values = RENAMED[key]
            key, new = new_key, values.get(new, new)
        if (key, new) != (body[0], old):
            print(f"S{stage}: {body[0]} {old}  ->  {key} {new}")
        lines.append(f"{key}    {new}")
    for key, new in ADDED.get(stage, {}).items():
        print(f"S{stage}: added {key} {new}")
        lines.append(f"{key}    {new}")
    (out_dir / f"S{stage}_{LABEL}.ecf").write_text("\n".join(lines) + "\n")
    if stage == 5:
        epf = RECORD / "control_files_Stage5" / f"S5_fit_par_{LABEL}.epf"
        (out_dir / f"S5_fit_par_{LABEL}.epf").write_text(epf.read_text())
    return str(out_dir) + "/"


def main() -> None:
    """Run the stage named on the command line."""
    if len(sys.argv) != 3 or sys.argv[2] not in ("3", "4", "5"):
        raise SystemExit(__doc__)
    run, stage = pathlib.Path(sys.argv[1]), int(sys.argv[2])
    ecf_dir = write_control_file(run, stage, len(os.sched_getaffinity(0)))
    if stage == 4:  # the limb-darkening grid point and the PRISM throughput, as the survey driver fetches them
        subprocess.run(
            [sys.executable, "-I", str(DRIVER / "prefetch_ld.py"), str(LD_DATA), "stagger", *STAR, "JWST_NIRSpec_Prism"],
            check=True,
            timeout=1800,
        )
    module, name = STAGES[stage]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=ecf_dir)


if __name__ == "__main__":
    main()
