"""Run one Eureka! stage of WASP-39b PRISM with the published control files of Zenodo record 17295045.

usage: run_baseline.py RUN_DIR STAGE [K N STRIDE FIT]
  RUN_DIR  holds the record's output of the stage before, in its own folder names (Stage2/, Stage3/S3_.../, ...)
  STAGE    3, 4 or 5
  K N STRIDE FIT  Stage 5 only: fit chunk K of N of every STRIDE-th channel, with the orbit held at the record's
           white-light result. FIT is lsq (the least-squares fit alone) or short (emcee with 1500 steps, 500 of
           them burn-in; the record's 5000 steps take 2.5 hours a channel here). Without them Stage 5 fits the
           white light curve and channel 0, as the record does.

Each published control file is used as it is. Only the keys in the tables below are changed, and each change is
printed. Outputs go to RUN_DIR/Stage<N>_here/ (Stage 5: its <FIT>_chunk<K>/ or white/).
"""

import csv
import importlib
import os
import pathlib
import subprocess
import sys

import numpy as np

PAPER = pathlib.Path(__file__).resolve().parents[3]
RECORD = PAPER / "records" / "published_spectra" / "raw" / "zenodo_17295045_WASP-39b_PRISM_Schleich2025" / "unpacked"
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
# It also reads the disperser from `filter`, which the record's Stage 3 file does not hold (its key was `inst_filter`).
ADDED = {4: {"mad_sigma": "None", "filter": "PRISM"}}
# The record's stellar parameters (its S4 file), for the limb-darkening grid point
STAR = ("0.01", "5485", "4.453")
NCHANNEL = 293  # channels of the record's Stage 4 light curves
FITS = {"lsq": {"fit_method": "[lsq]"}, "short": {"run_nsteps": "1500", "run_nburn": "500"}}
SEED = 1000  # first chunk's seed for Eureka!'s walker start positions, as in the survey driver


def white_orbit(run: pathlib.Path) -> dict[str, str]:
    """Return t0, inc and a of the record's own white-light fit (the Mean column of its emcee table)."""
    table = next((run / "published_Stage5").glob("S5_*/ap6_bg9/S5_emcee_fitparams_white.csv"))
    with table.open() as f:
        return {row["Parameter"]: row["Mean"] for row in csv.DictReader(f) if row["Parameter"] in ("t0", "inc", "a")}


def write_control_file(run: pathlib.Path, stage: int, ncpu: int, chunk: tuple[int, int, int, str] | None = None) -> str:
    """Write the published control file of a stage with the listed changes; return its folder."""
    source = RECORD / f"control_files_Stage{stage}" / f"S{stage}_{LABEL}.ecf"
    changes = dict(
        NO_EFFECT, topdir=str(run) + "/", ncpu=str(ncpu), inputdir=INPUT[stage], outputdir=f"Stage{stage}_here/"
    )
    if stage == 4:
        # the record names its own copy of the PRISM throughput file; the one ExoTiC-LD ships for this mode is used
        changes.update(exotic_ld_direc=str(LD_DATA) + "/", exotic_ld_file="None")
    tag = ""
    if stage == 5:
        k, n, stride, fit = chunk or (0, 1, NCHANNEL, "")  # without a chunk: the white fit and channel 0
        mine = list(range(0, NCHANNEL, stride))[k::n]
        tag = f"{fit}_chunk{k:02d}" if chunk else "white"
        changes.update(
            FITS.get(fit, {}), fit_par=f"./S5_fit_par_{LABEL}.epf", outputdir=f"Stage5_here/{tag}/", ncpu="1"
        )
    out_dir = run / "ecf" / f"s{stage}{tag}"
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
        with (out_dir / f"S{stage}_{LABEL}.ecf").open("a") as f:
            f.write(f"skip_channels    {[c for c in range(NCHANNEL) if c not in mine]}\n")
        epf = (RECORD / "control_files_Stage5" / f"S5_fit_par_{LABEL}.epf").read_text().splitlines()
        if chunk:  # hold the orbit at the record's white-light result, so no chunk repeats the white fit
            orbit = white_orbit(run)
            for i, line in enumerate(epf):
                name = line.split()[0] if line.split() else ""
                if name in orbit:
                    print(f"S5 epf: {line.strip()}  ->  {name} {orbit[name]} 'fixed'")
                    epf[i] = f"{name}    {orbit[name]}    'fixed'    {orbit[name]}    1    N"
        (out_dir / f"S5_fit_par_{LABEL}.epf").write_text("\n".join(epf) + "\n")
    return str(out_dir) + "/"


def main() -> None:
    """Run the stage named on the command line."""
    chunked = len(sys.argv) == 7
    if len(sys.argv) not in (3, 7) or sys.argv[2] not in ("3", "4", "5") or (chunked and sys.argv[2] != "5"):
        raise SystemExit(__doc__)
    if chunked and sys.argv[6] not in FITS:
        raise SystemExit(f"FIT is {sys.argv[6]}: use one of {sorted(FITS)}")
    run, stage = pathlib.Path(sys.argv[1]), int(sys.argv[2])
    chunk = (int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]) if chunked else None
    ecf_dir = write_control_file(run, stage, len(os.sched_getaffinity(0)), chunk)
    if stage == 5:
        np.random.seed(SEED + (chunk[0] if chunk else 0))  # Eureka! draws walker starts from numpy's global generator
    if stage == 4:  # the limb-darkening grid point and the PRISM throughput, as the survey driver fetches them
        subprocess.run(
            [
                sys.executable,
                "-I",
                str(DRIVER / "prefetch_ld.py"),
                str(LD_DATA),
                "stagger",
                *STAR,
                "JWST_NIRSpec_Prism",
            ],
            check=True,
            timeout=1800,
        )
    module, name = STAGES[stage]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=ecf_dir)


if __name__ == "__main__":
    main()
