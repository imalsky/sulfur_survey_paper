"""Run one Eureka! stage of a published NIRCam grism reduction with the record's own control files.

usage: run_baseline.py RUN_DIR STAGE [K N STRIDE FIT]
  RUN_DIR  holds the record's products, in its own file names, and is named for the record:
           f322w2  WASP-39b NIRCam F322W2, Zenodo 10161743 (Stage 3 spectra: Stage3/NIRCam_F322W2_Spectra.h5;
                   the record's Stage 4 file: published_Stage4/S4_wasp39b_ap0_bg0_LCData.h5)
           f444w   GJ 341 b NIRCam F444W visit 1, Zenodo 10572758
                   (Stage 3 spectra: Stage3/S3_gj341_t1_ap3_bg30_SpecData.h5)
  STAGE    4 or 5. Stage 3 starts from Stage 2 products that neither record holds, and is refused with the reason.
           Stage 5 exists for f444w only: the f322w2 record has no Stage 5 control file of its own.
  K N STRIDE FIT  Stage 5 only, all four: fit chunk K of N of every STRIDE-th channel. FIT is lsq (the least-squares
           fit alone) or short (emcee with 1500 steps, 500 of them burn-in; the record's 10000 steps take far longer).
           The record fits no white light curve, so every channel is fitted with the orbit held where the record's
           parameter file holds it. Stage 5 reads our own Stage 4 output in RUN_DIR/Stage4_here/.

Each published control file is used as it is. Only the keys in the tables below are changed, and each change is
printed: a key Eureka! 1.4 names differently, a key 1.4 never reads (left in the file), a key added because 1.4
needs it, and a path. Outputs go to RUN_DIR/Stage<N>_here/ (Stage 5: its <FIT>_chunk<K>/).
"""

import importlib
import importlib.util
import os
import pathlib
import re
import sys
from dataclasses import dataclass, field

import h5py
import numpy as np

PAPER = pathlib.Path(__file__).resolve().parents[2]
RAW = PAPER / "records" / "published_spectra" / "raw"
LD_DATA = PAPER / "data" / "reduction_reference_files" / "exotic_ld_data"
EUREKA = pathlib.Path(str(importlib.util.find_spec("eureka").origin)).parent
STAGES = {
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
STAGE_DIRS = {4: "S4_generate_lightcurves", 5: "S5_lightcurve_fitting"}
# The library modules whose attribute reads count as "Eureka! reads this key" besides the stage's own folder
LIB_MODULES = ("util.py", "readECF.py", "manageevent.py", "clipping.py", "logedit.py")
# Keys of an older Eureka! that 1.4 names differently: old key -> (new key, {old value: new value})
RENAMED = {
    "format": ("data_format", {"eureka_nometa": "custom"}),
    "data_inst": ("inst", {}),
    "inst_filter": ("filter", {}),
}
# Keys that change no number: plots
NO_EFFECT = {"hide_plots": "True", "isplots_S4": "1", "isplots_S5": "1"}
FITS = {"lsq": {"fit_method": "[lsq]"}, "short": {"run_nsteps": "1500", "run_nburn": "500"}}
# Keys that cannot sit in a control file: 1.4's reader changes its own key table while it reads an `inst` line, and
# stops with "dictionary changed size". They are set on the meta object after the file is read.
META_ONLY = ("inst",)
SEED = 1000  # first chunk's seed for Eureka!'s walker start positions, as in the survey driver
NO_STAGE3 = (
    "Stage 3 cannot be rerun: it needs the Stage 2 calints files, which the record does not hold "
    "(it holds the Stage 3 spectra, the Stage 3 output). Stage 4 is the earliest stage."
)


@dataclass(frozen=True)
class Record:
    """What one published record gives and what Eureka! 1.4 needs added to its Stage 4 file."""

    label: str  # the eventlabel of the record's control files
    spectra: str  # the record's Stage 3 spectra, under RUN_DIR
    ecf: dict[int, pathlib.Path]  # the record's control file of each stage
    epf: pathlib.Path | None  # the record's Stage 5 fit-parameter file
    ld_point: str  # the ExoTiC-LD stagger grid folder nearest the star, under stagger/MH0.0/
    throughput: str  # the ExoTiC-LD throughput file of the filter
    nchannel: int  # channels of the record's Stage 4 light curves
    bins_from: str | None = None  # the record's Stage 4 file, when its bin file is not in the archive
    added: dict[str, str] = field(default_factory=dict)  # keys 1.4 needs and the record's file does not hold
    no_stage5: str = ""  # why the record has no Stage 5 control file of its own to run


F322W2_ECF = RAW / "zenodo_10161743/control_files/ZENODO/3_SPECTROSCOPIC_LIGHT_CURVES/NIRCam_F322W2/R100"
F444W_ECF = (
    RAW / "zenodo_10572758_GJ341b_NIRCam/unpacked/GJ341b_JWST_NIRCam_Zenodo/extraction_control_files/Eureka/visit1"
)
RECORDS = {
    "f322w2": Record(
        label="wasp39b",
        spectra="Stage3/NIRCam_F322W2_Spectra.h5",
        ecf={4: F322W2_ECF / "S4_wasp39b.ecf"},
        epf=None,
        ld_point="teff5500/logg4.5",
        throughput="JWST_NIRCam_F322W2_throughput.csv",
        nchannel=49,
        bins_from="published_Stage4/S4_wasp39b_ap0_bg0_LCData.h5",
        # 1.4 runs a column-outlier test at Stage 4 that the record's version did not have: switched off here
        added={"mad_sigma": "None"},
        no_stage5=(
            "the record holds no Stage 5 control file for its 49-channel light curves; the public ERS_NIRCam Stage 5 "
            "file was written for a different Stage 4 file (110 channels and a white light curve), and its parameter "
            "file holds white_fixed rows that need that white light curve"
        ),
    ),
    "f444w": Record(
        label="gj341_t1",
        spectra="Stage3/S3_gj341_t1_ap3_bg30_SpecData.h5",
        ecf={4: F444W_ECF / "S4_gj341_t1.ecf", 5: F444W_ECF / "S5_gj341_t1.ecf"},
        epf=F444W_ECF / "S5_fit_par_t1_spec.epf",
        ld_point="teff4500/logg4.5",
        throughput="JWST_NIRCam_F444_throughput.csv",
        nchannel=55,
        # as above; and the file has no key naming the instrument, which 1.4 cannot read from a custom Stage 3 file
        added={"mad_sigma": "None", "inst": "nircam"},
    ),
}


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")


def unread_keys(keys: list[str], stage: int) -> list[str]:
    """Return the keys that appear nowhere in the stage's Eureka! 1.4 source or its shared library modules."""
    files = list((EUREKA / STAGE_DIRS[stage]).glob("*.py")) + [EUREKA / "lib" / name for name in LIB_MODULES]
    source = "\n".join(f.read_text() for f in files)
    return [key for key in keys if not re.search(rf"\b{re.escape(key)}\b", source)]


def edit_lines(lines: list[str], changes: dict[str, str], stage: int) -> list[str]:
    """Return the control file's lines with the keys of `changes` and of RENAMED replaced; print each change."""
    out = []
    for line in lines:
        body = line.split("#", 1)[0].split()
        if not body or body[0] not in set(changes) | set(RENAMED):
            out.append(line)
            continue
        key, old = body[0], " ".join(body[1:])
        new = changes.get(key, old)
        if key in RENAMED:
            new_key, values = RENAMED[key]
            key, new = new_key, values.get(new, new)
        if (key, new) != (body[0], old):
            say(f"S{stage}: {body[0]} {old}  ->  {key} {new}")
        out.append(f"{key}    {new}")
    return out


def write_bins(run: pathlib.Path, record: Record, out_dir: pathlib.Path) -> str:
    """Write the record's bin edges, from its published Stage 4 file, to a text file; return its path."""
    with h5py.File(run / str(record.bins_from)) as f:
        edges = np.column_stack([f["wave_low"][()], f["wave_hi"][()]])
    path = out_dir / "wave_input.txt"
    np.savetxt(path, edges, fmt="%.17g")
    return str(path)


def stage4_input(run: pathlib.Path, record: Record) -> str:
    """Link the record's Stage 3 spectra under the name Eureka! 1.4 looks for; return the folder."""
    folder = run / "Stage3_input"
    folder.mkdir(exist_ok=True)
    link = folder / f"S3_{record.label}_ap0_bg0_SpecData.h5"
    link.unlink(missing_ok=True)
    link.symlink_to(run / record.spectra)
    say(f"S3 input: {record.spectra} linked as {link.relative_to(run)} (1.4 finds its input by that name)")
    return str(folder) + "/"


def stage5_input(run: pathlib.Path, record: Record) -> str:
    """Return the newest of our Stage 4 runs, relative to RUN_DIR."""
    runs = sorted((run / "Stage4_here").glob(f"S4_*_{record.label}_run*/ap0_bg0"), key=lambda p: p.stat().st_mtime)
    if not runs:
        raise SystemExit(f"no Stage 4 output under {run / 'Stage4_here'}: run Stage 4 first")
    return str(runs[-1].relative_to(run)) + "/"


def check_ld(record: Record) -> None:
    """Refuse when the ExoTiC-LD files of the record are not on disk (Eureka! would download them)."""
    needed = [
        LD_DATA / "stagger" / "MH0.0" / record.ld_point / "stagger_spectra.dat",
        LD_DATA / "Sensitivity_files" / record.throughput,
    ]
    missing = [str(p) for p in needed if not p.exists()]
    if missing:
        raise SystemExit(f"ExoTiC-LD files missing, and Eureka! would download them: {missing}")


def write_control_file(
    run: pathlib.Path, record: Record, stage: int, chunk: tuple[int, int, int, str] | None = None
) -> tuple[str, dict[str, str]]:
    """Write the published control file of a stage with the listed changes.

    Returns its folder and the META_ONLY keys, which are left out of the file.
    """
    tag = f"{chunk[3]}_chunk{chunk[0]:02d}" if chunk else ""
    out_dir = run / "ecf" / f"s{stage}{tag}"
    out_dir.mkdir(parents=True, exist_ok=True)
    changes = dict(NO_EFFECT, topdir=str(run) + "/", outputdir=f"Stage{stage}_here/{tag}".rstrip("/") + "/")
    lines = record.ecf[stage].read_text().splitlines()
    if stage == 4:
        changes["inputdir"] = stage4_input(run, record)
        # the record's data folder is its author's; the ExoTiC-LD files are the survey's own copy
        changes["exotic_ld_direc"] = str(LD_DATA) + "/"
        if record.bins_from:
            changes["wave_input"] = write_bins(run, record, out_dir)
    else:
        changes.update(FITS.get(chunk[3] if chunk else "", {}), inputdir=stage5_input(run, record), ncpu="1")
    names = [line.split("#", 1)[0].split()[0] for line in lines if line.split("#", 1)[0].split()]
    for key in unread_keys([k for k in names if k not in changes and k not in RENAMED], stage):
        say(f"S{stage}: key {key} is not read by Eureka! 1.4 (left as in the record)")
    lines = edit_lines(lines, changes, stage)
    for key, new in record.added.items() if stage == 4 else []:
        say(f"S{stage}: added {key} {new}")
        lines.append(f"{key}    {new}")
    on_meta = {}
    for line in [line for line in lines if (line.split("#", 1)[0].split() or [""])[0] in META_ONLY]:
        key, *value = line.split()
        on_meta[key] = " ".join(value)
        lines.remove(line)
        say(f"S{stage}: {key} {on_meta[key]} is set on the meta object, not in the file (1.4's reader fails on it)")
    if stage == 5 and chunk:
        mine = set(range(0, record.nchannel, chunk[2])[chunk[0] :: chunk[1]])
        skip = [c for c in range(record.nchannel) if c not in mine]
        say(f"S5: added skip_channels (every channel but {sorted(mine)})")
        lines.append(f"skip_channels    {skip}")
    if stage == 5 and record.epf:
        (out_dir / record.epf.name).write_text(record.epf.read_text())
    (out_dir / record.ecf[stage].name).write_text("\n".join(lines) + "\n")
    return str(out_dir) + "/", on_meta


def parse_args() -> tuple[pathlib.Path, Record, int, tuple[int, int, int, str] | None]:
    """Read and check the command line; return RUN_DIR, its record, the stage and the Stage 5 chunk."""
    argv = sys.argv[1:]
    if len(argv) not in (2, 6) or argv[1] not in ("3", "4", "5"):
        raise SystemExit(__doc__)
    run, stage = pathlib.Path(argv[0]).resolve(), int(argv[1])
    if run.name not in RECORDS:
        raise SystemExit(f"RUN_DIR must be named one of {sorted(RECORDS)}, not {run.name!r}")
    record = RECORDS[run.name]
    if stage == 3:
        raise SystemExit(NO_STAGE3)
    if stage not in record.ecf:
        raise SystemExit(f"Stage {stage} cannot be rerun for {run.name}: {record.no_stage5}")
    if (stage == 5) != (len(argv) == 6):
        raise SystemExit("Stage 5 takes K N STRIDE FIT and Stage 4 takes none")
    if len(argv) == 6 and argv[5] not in FITS:
        raise SystemExit(f"FIT is {argv[5]}: use one of {sorted(FITS)}")
    chunk = (int(argv[2]), int(argv[3]), int(argv[4]), argv[5]) if len(argv) == 6 else None
    return run, record, stage, chunk


def main() -> None:
    """Run the stage named on the command line."""
    run, record, stage, chunk = parse_args()
    check_ld(record)
    ecf_dir, on_meta = write_control_file(run, record, stage, chunk)
    if chunk:
        np.random.seed(SEED + chunk[0])  # noqa: NPY002  (Eureka! draws walker starts from numpy's global generator)
    say(f"running Stage {stage} with {len(os.sched_getaffinity(0))} CPU(s), control file in {ecf_dir}")
    module, name = STAGES[stage]
    stage_run = getattr(importlib.import_module(module), name)
    if not on_meta:
        stage_run(record.label, ecf_path=ecf_dir)
        return
    meta = importlib.import_module("eureka.S4_generate_lightcurves.s4_meta").S4MetaClass(
        ecf_dir, f"S4_{record.label}.ecf"
    )
    for key, value in on_meta.items():
        setattr(meta, key, value)
    stage_run(record.label, input_meta=meta)


if __name__ == "__main__":
    main()
