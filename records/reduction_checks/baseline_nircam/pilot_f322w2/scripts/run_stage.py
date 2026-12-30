"""Run one Eureka! 1.4 stage of the WASP-39b NIRCam F322W2 pilot (program 1366 obs 2) for one named arm.

usage: run_stage.py PILOT_DIR ARM STAGE
  PILOT_DIR  the pilot work folder: uncal/ (the downloaded uncal files), record/ (the record's Zenodo files), and
             runs/ARM/ (written)
  ARM    a key of ARMS below: the record's settings ("record") or one change from them
  STAGE  1, 2, 3 or 4

Control files: Stages 1-3 start from the public ERS_NIRCam files (Ahrer et al. 2023, the reduction the
record's spectra come from); Stage 4 from the record's own R100 file (Zenodo 10161743). Only the keys of the
tables below are changed, and every change is printed. Outputs: PILOT_DIR/runs/ARM/Stage<N>/S<N>_*_run*/.
The arm "era" reads the CRDS cache folder from the environment variable CRDS_PATH.
An arm reads its input from the arm named in its "input" entry (default: itself) for the stage before.
"""

import importlib
import os
import pathlib
import sys

import eureka
import h5py
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from eureka.S3_data_reduction import bright2flux, optspex

PAPER = pathlib.Path(__file__).resolve().parents[5]  # the repository root, which holds methods.md
UNCAL = pathlib.Path("uncal")  # in PILOT_DIR
ERS = PAPER / "records" / "reduction_recipe_notes" / "public_control_files" / "ERS_NIRCam" / "ecf"
RECORD = PAPER / "records" / "published_spectra" / "raw" / "zenodo_10161743"
RECORD_S4 = RECORD / "control_files" / "ZENODO" / "3_SPECTROSCOPIC_LIGHT_CURVES" / "NIRCam_F322W2" / "R100"
# the record's Stage 4 light-curve folder, in PILOT_DIR
RECORD_LC = pathlib.Path("record") / "ZENODO" / "3_SPECTROSCOPIC_LIGHT_CURVES" / "NIRCam_F322W2" / "R100"
LD_DATA = PAPER / "data" / "reduction_reference_files" / "exotic_ld_data"
LABEL = "nircam_wasp39b"
SOURCE = {
    1: ERS / "S1_nircam_wasp39b.ecf",
    2: ERS / "S2_nircam_wasp39b.ecf",
    3: ERS / "S3_nircam_wasp39b.ecf",
    4: RECORD_S4 / "S4_wasp39b.ecf",
}
STAGES = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
}
# Keys an older Eureka! names differently: old key -> (new key, {old value: new value})
RENAMED = {
    "inst_filter": ("filter", {}),
    "format": ("data_format", {"eureka_nometa": "eureka"}),
}
# Keys of the old files that 1.4 does not read and that are dropped (a value 1.4 would misread)
DROPPED = {4: ("data_inst",)}
# Keys that change no number: plots
NO_EFFECT = {"hide_plots": "True", "isplots_S1": "1", "isplots_S3": "1", "isplots_S4": "1", "testing_S1": "False"}
# Changes every arm needs in Eureka! 1.4 (the reason is in the comment beside each)
NEEDED = {
    # "half" would be half of the machine, not of the CPUs this process may use
    1: {"ramp_fit_max_cores": None, "maximum_cores": "'{ncpu}'", "ncpu": "{ncpu}"},
    2: {"skip_imprint_subtract": None, "skip_msa_flagging": None},
    3: {
        "ncpu": "{ncpu}",
        # the record's spectra cover detector columns 4-1723 and rows 4-63 (its x and y axes); the ERS file says
        # xwindow [4,1704], so it did not make them; the window is set to the record's columns
        "xwindow": "[4,1724]",
        # the record's wavelengths equal Eureka!'s built-in F322W2 cubic to 2e-7 um; 1.4 uses it only when asked
        "poly_wavelength": "True",
        # the record's Eureka! had no bg_method key and used the standard deviation in the background clip
        # (inferred); 1.4 takes the standard deviation for any value other than mean or median
        "bg_method": "std",
    },
    4: {"mad_sigma": "None"},  # a column test the record's Eureka! did not have
}
GLBS = {
    "grouplevel_bg": "True",
    "masktrace": "True",
    "expand_mask": "8",
    "window_len": "11",
    "ignore_low": "None",
    "ignore_hi": "1720",
    "bg_y1": "16",
    "bg_y2": "16",
    "bg_deg": "0",
    "bg_method": "median",
    "p3thresh": "3",
    "bg_x1": "None",
    "bg_x2": "None",
}
# Each arm: its changes by stage, the arm whose output of the previous stage it reads, and the Stage 3 repairs
ARMS = {
    "record": {},
    "glbs": {"changes": {1: GLBS}},
    "glbs_rxr": {"changes": {1: dict(GLBS, bg_row_by_row="True", bg_x1="4", bg_x2="1724")}},
    # Stage 3 of glbs_rxr inherits bg_row_by_row True from the Stage 1 metadata, and 1.4's Stage 3 row-by-row
    # step returns an all-NaN frame; this arm sets it False in the Stage 3 file, as the record's Stage 3 ran
    "glbs_rxr_s3off": {"input": {3: "glbs_rxr"}, "changes": {3: {"bg_row_by_row": "False"}}},
    "sig10": {"changes": {1: {"minimum_sigclip_groups": "10"}}},
    "gain": {"input": {3: "record"}, "repair": "gain"},
    "both": {"input": {3: "record"}, "repair": "both"},
    "dqmask": {"input": {3: "record"}, "changes": {3: {"dqmask": "True"}}},
    "bgmean": {"input": {3: "record"}, "changes": {3: {"bg_method": "mean"}}},
    "bghw13": {"input": {3: "record"}, "changes": {3: {"bg_hw": "13"}}},
    "nfiles1": {"input": {3: "record"}, "changes": {3: {"nfiles": "1"}}},
    "wavepipe": {"input": {3: "record"}, "changes": {3: {"poly_wavelength": "False"}}},
    # the record-era flat (jwst_nircam_flat_0142, CRDS 0967-1030) is exactly 1 on the aperture: skipping the flat
    # reproduces it
    "noflat": {"input": {2: "record"}, "changes": {2: {"skip_flat_field": "True"}}},
    # the record's Stage 3 input file is named ap5_bg14 (S4 Meta_Save), against spec_hw 9 in the ERS file
    "aphw5": {"input": {3: "record"}, "changes": {3: {"spec_hw": "5"}}},
    # all three record-era candidates at once: no flat, spec_hw 5, the pre-jwst_0959 gain map (placed by the repair)
    "era": {
        "input": {3: "noflat"},
        "repair": "gain",
        "changes": {
            3: {
                "spec_hw": "5",
                "gainfile": "jwst_nircam_gain_0056.fits",  # in $CRDS_PATH/references/jwst/nircam, see stage_changes
            }
        },
    },
}


def say(text: str) -> None:
    """Print one line."""
    sys.stdout.write(text + "\n")
    sys.stdout.flush()


def crds_nircam() -> pathlib.Path:
    """Return the NIRCam reference-file folder of the CRDS cache named by the environment variable CRDS_PATH."""
    crds = os.environ.get("CRDS_PATH")
    if not crds:
        raise SystemExit("CRDS_PATH is not set: export it to the CRDS cache folder (the one holding references/)")
    return pathlib.Path(crds) / "references" / "jwst" / "nircam"


def newest_run(folder: pathlib.Path) -> pathlib.Path:
    """Return the newest stage run folder under folder."""
    runs = sorted(folder.glob("S[0-9]_*"), key=lambda p: p.stat().st_mtime)
    if not runs:
        raise SystemExit(f"no stage run folder under {folder}")
    return runs[-1]


def write_bins(pilot: pathlib.Path, out_dir: pathlib.Path) -> str:
    """Write the record's 49 bin edges, from its Stage 4 file, to a text file; return its path."""
    with h5py.File(pilot / RECORD_LC / "S4_wasp39b_ap0_bg0_LCData.h5") as f:
        edges = np.column_stack([f["wave_low"][()], f["wave_hi"][()]])
    path = out_dir / "wave_input.txt"
    np.savetxt(path, edges, fmt="%.17g")
    return str(path)


def stage_changes(pilot: pathlib.Path, arm: str, stage: int, out_dir: pathlib.Path, ncpu: int) -> dict[str, str | None]:
    """Return every key to change in the stage's source file: path, plots, needed and the arm's own."""
    spec = ARMS[arm]
    changes: dict[str, str | None] = dict(NO_EFFECT, topdir=str(pilot) + "/")
    changes["outputdir"] = str(pathlib.Path("runs") / arm / f"Stage{stage}") + "/"
    if stage == 1:
        changes["inputdir"] = str(UNCAL) + "/"
    else:
        source_arm = spec.get("input", {}).get(stage, arm)
        source = newest_run(pilot / "runs" / source_arm / f"Stage{stage - 1}")
        changes["inputdir"] = str(source.relative_to(pilot)) + "/"
    if stage == 4:
        changes.update(wave_input=write_bins(pilot, out_dir), exotic_ld_direc=str(LD_DATA) + "/")
    for key, value in NEEDED.get(stage, {}).items():
        changes[key] = None if value is None else value.format(ncpu=ncpu)
    changes.update(spec.get("changes", {}).get(stage, {}))
    if "gainfile" in changes:
        changes["gainfile"] = str(crds_nircam() / changes["gainfile"])
    return changes


def write_control_file(pilot: pathlib.Path, arm: str, stage: int, ncpu: int) -> pathlib.Path:
    """Write the source control file of the stage with the arm's changes; print each change; return its folder."""
    out_dir = pilot / "runs" / arm / "ecf" / f"s{stage}"
    out_dir.mkdir(parents=True, exist_ok=True)
    changes = stage_changes(pilot, arm, stage, out_dir, ncpu)
    dropped = set(DROPPED.get(stage, ()))
    seen, lines = set(), []
    for line in SOURCE[stage].read_text().splitlines():
        body = line.split("#", 1)[0].split()
        if body and body[0] in dropped:
            say(f"S{stage} {arm}: {body[0]} {' '.join(body[1:])}  ->  dropped (1.4 reads it from the Stage 3 file)")
            continue
        if not body or body[0] not in set(changes) | set(RENAMED):
            lines.append(line)
            continue
        key, old = body[0], " ".join(body[1:])
        seen.add(key)
        new = changes.get(key, old)
        if key in RENAMED:
            new_key, values = RENAMED[key]
            key, new = new_key, values.get(old, old)
        if new is None:
            say(f"S{stage} {arm}: {body[0]} {old}  ->  removed (Eureka! 1.4 does not read it)")
            continue
        if (key, new) != (body[0], old):
            say(f"S{stage} {arm}: {body[0]} {old}  ->  {key} {new}")
        lines.append(f"{key}    {new}")
    for key, new in changes.items():
        if key not in seen and new is not None:
            say(f"S{stage} {arm}: added {key} {new}")
            lines.append(f"{key}    {new}")
    (out_dir / f"S{stage}_{LABEL}.ecf").write_text("\n".join(lines) + "\n")
    return out_dir


def repair_gain_map_cut() -> None:
    """Copy of `repair_gain_map_cut` in code/reduction_pipeline/reduce.py (read there, not imported)."""
    shipped = bright2flux.dn2electrons

    def dn2electrons(data, meta, log):
        if meta.gainfile is None:
            meta.gainfile = bright2flux.retrieve_ancil(data.attrs["filename"], "gain")
        science, gain_header = data.attrs["mhdr"], fits.getheader(meta.gainfile)
        ny, nx = science["SUBSIZE2"], science["SUBSIZE1"]
        y0 = science["SUBSTRT2"] - gain_header["SUBSTRT2"]
        x0 = science["SUBSTRT1"] - gain_header["SUBSTRT1"]
        gain = fits.getdata(meta.gainfile)[max(y0, 0) : y0 + ny, max(x0, 0) : x0 + nx]
        if y0 < 0 or x0 < 0 or gain.shape != (ny, nx):
            raise ValueError(f"gain map {meta.gainfile} does not cover the subarray: {y0} {x0} {ny} {nx}")
        log.writelog(f"  Gain map {meta.gainfile} cut at row {y0}, column {x0}, shape {gain.shape}")
        meta.gain = gain
        try:
            return shipped(data, meta, log)
        finally:
            meta.gain = None

    bright2flux.dn2electrons = dn2electrons


def repair_median_frame_clip() -> None:
    """Copy of `repair_median_frame_clip` in code/reduction_pipeline/reduce.py (read there, not imported)."""

    def nan_aware_clip(data, **kwargs):
        kwargs.update(cenfunc="median", stdfunc="std")
        return sigma_clip(data, **kwargs)

    optspex.sigma_clip = nan_aware_clip


def main() -> None:
    """Run the stage named on the command line."""
    if len(sys.argv) != 4 or sys.argv[2] not in ARMS or sys.argv[3] not in ("1", "2", "3", "4"):
        raise SystemExit(__doc__)
    pilot, arm, stage = pathlib.Path(sys.argv[1]).resolve(), sys.argv[2], int(sys.argv[3])
    if eureka.__version__ != "1.4":
        raise SystemExit(f"Eureka! {eureka.__version__} is installed; the pilot is written for 1.4")
    ncpu = len(os.sched_getaffinity(0))
    ecf_dir = write_control_file(pilot, arm, stage, ncpu)
    repair = ARMS[arm].get("repair")
    if stage == 3 and repair:
        repair_gain_map_cut()
        if repair == "both":
            repair_median_frame_clip()
        say(f"S3 {arm}: repairs applied: {'gain map cut' if repair == 'gain' else 'gain map cut, median-frame clip'}")
    say(f"running Stage {stage} of arm {arm} with {ncpu} CPU(s), control file in {ecf_dir}")
    module, name = STAGES[stage]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=str(ecf_dir) + "/")
    say(f"STAGE_DONE {arm} {stage}")


if __name__ == "__main__":
    main()
