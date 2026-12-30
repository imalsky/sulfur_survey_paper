"""Run one Eureka! stage of WASP-15b with the published BOWIE-ALIGN control files (Zenodo record 14779026).

usage: run_baseline.py RUN_DIR DET STAGE ARM [GRID]
  RUN_DIR  holds DET/Stage1/ with the published Stage 1 images, or DET/uncal/ with the raw files for Stage 1
  DET      nrs1 or nrs2
  STAGE    1, 2, 3, 4 or 5
  ARM      shipped (Eureka! 1.4 as released), gain (the gain-map cut repaired) or both (and the median-frame
           test repaired); Stages 1 and 2 have no arm and take "shipped"
  GRID     R100 or R400, for Stages 4 and 5: the bins of the published spectrum of that name

Each published control file is used as it is. Only the keys in the tables below are changed, and each change is
printed. Outputs: RUN_DIR/DET/Stage1 (when Stage 1 is run), Stage2, Stage3_ARM, Stage4_ARM_GRID, Stage5_ARM_GRID.
"""

import importlib
import os
import pathlib
import subprocess
import sys

import numpy as np

PAPER = pathlib.Path(__file__).resolve().parents[3]
RECORD = PAPER / "records" / "published_spectra" / "raw" / "zenodo_14779026"
CONTROL = RECORD / "extraction_input_files" / "Eureka_r1" / "Eureka_WASP-15b_control_files"
SPECTRA = RECORD / "transmission_spectra" / "Eureka_r1"
SPECTRUM = {
    "R100": "WASP-15b_Eureka_transmsission_spectrum_R100_4July24.dat",
    "R400": "WASP-15b_Eureka_transmsission_spectrum_R400_17July24.dat",
}
LD_DATA = PAPER / "data" / "reduction_reference_files" / "exotic_ld_data"
DRIVER = PAPER / "code" / "reduction_pipeline"
STAGES = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
# Keys of an older Eureka! that 1.4 names differently: old key -> (new key, {old value: new value})
RENAMED = {
    "custom_bin_file": ("wave_input", {}),
    "compute_ld": ("compute_ld", {"True": "exotic-ld"}),
    "exotic_ld_grid": ("exotic_ld_grid", {"3D": "stagger"}),
}
# Keys that change no number: plots and CPU counts
NO_EFFECT = {"hide_plots": "True", "isplots_S1": "1", "isplots_S3": "1", "isplots_S4": "1", "isplots_S5": "1"}
# The paper's Eureka! (commit e8ea1d1c) has no column-outlier test at Stage 4; 1.4 runs one unless it is switched off.
ADDED = {4: {"mad_sigma": "None"}}
# The published light curves mask the points of a binned clip at 3 sigma with a box of 5, on both detectors, and show
# no unbinned clip (mask_rule.py, compare_lc.py). The record's files say 5 sigma, and on NRS2 a box of 20 and an
# unbinned clip. The values that reproduce the published light curves are used.
PUBLISHED_PRODUCT = {4: {"clip_unbinned": "False", "clip_binned": "True", "sigma": "3", "box_width": "5"}}


def newest_run(folder: pathlib.Path) -> pathlib.Path:
    """Return the newest stage run folder under folder."""
    runs = sorted(folder.glob("S[0-9]_*"), key=lambda p: p.stat().st_mtime)
    if not runs:
        raise FileNotFoundError(f"no stage run folder under {folder}")
    return runs[-1]


def bins_file(run: pathlib.Path, det: str, grid: str) -> tuple[pathlib.Path, float, float]:
    """Write the bin edges of the published spectrum that fall on this detector; return the file and its range."""
    centre, half = np.loadtxt(SPECTRA / SPECTRUM[grid], usecols=(0, 1), unpack=True)
    gap = int(np.argmax(np.diff(centre)))  # the detector gap is the largest step between bin centres
    use = slice(0, gap + 1) if det == "nrs1" else slice(gap + 1, None)
    lo, hi = centre[use] - half[use], centre[use] + half[use]
    path = run / det / f"bins_{grid}.txt"
    np.savetxt(path, np.column_stack([lo, hi]), fmt="%.9f")
    return path, float(lo.min()), float(hi.max())


def write_control_file(run: pathlib.Path, det: str, stage: int, arm: str, grid: str, ncpu: int) -> tuple[str, str]:
    """Write the published control file of a stage with the listed changes; return the event label and the folder."""
    label = f"nirspec_WASP-15_{det}"
    source = CONTROL / f"S{stage}_{label}.ecf"
    tag = {1: "", 2: "", 3: f"_{arm}", 4: f"_{arm}_{grid}", 5: f"_{arm}_{grid}"}[stage]
    changes = dict(NO_EFFECT, topdir=str(run) + "/", ncpu=str(ncpu), outputdir=f"{det}/Stage{stage}{tag}/")
    changes.update(PUBLISHED_PRODUCT.get(stage, {}))
    if stage == 1:
        # "half" would take half of the machine, not half of the CPUs this process may use
        changes.update(inputdir=f"{det}/uncal/", maximum_cores=f"'{ncpu}'")
    elif stage == 2:
        made_here = sorted((run / det / "Stage1").glob("S1_*"))
        changes["inputdir"] = (str(made_here[-1].relative_to(run)) if made_here else f"{det}/Stage1") + "/"
    elif stage == 3:
        changes["inputdir"] = str(newest_run(run / det / "Stage2").relative_to(run)) + "/"
    elif stage == 4:
        changes["inputdir"] = str(newest_run(run / det / f"Stage3_{arm}").relative_to(run)) + "/"
        path, lo, hi = bins_file(run, det, grid)
        changes.update(
            custom_bin_file=str(path), wave_min=repr(lo), wave_max=repr(hi), exotic_ld_direc=str(LD_DATA) + "/"
        )
    else:
        changes["inputdir"] = str(newest_run(run / det / f"Stage4_{arm}_{grid}").relative_to(run)) + "/"
        changes["fit_par"] = f"./S5_fit_par_{det}.epf"
    out_dir = run / "ecf" / det / f"s{stage}{tag}"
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
            print(f"S{stage} {det}: {body[0]} {old}  ->  {key} {new}")
        lines.append(f"{key}    {new}")
    for key, new in ADDED.get(stage, {}).items():
        print(f"S{stage} {det}: added {key} {new}")
        lines.append(f"{key}    {new}")
    (out_dir / f"S{stage}_{label}.ecf").write_text("\n".join(lines) + "\n")
    if stage == 5:
        (out_dir / f"S5_fit_par_{det}.epf").write_text((CONTROL / f"S5_fit_par_{det}.epf").read_text())
    return label, str(out_dir) + "/"


def restore_whole_frame_background() -> None:
    """Make `bg_deg` below 0 (one median of the background region per integration) work as in the paper's Eureka!.

    Eureka! 1.4 turned its masks from "True is good" into "True is bad", but this branch of `background.fitbg` still
    takes the median of `subdata[submask]`: now the bad pixels, so the background is NaN. The paper's version
    (commit e8ea1d1c) took the good ones. The published NRS2 file has `bg_deg -1`. In this branch the function
    only reads the mask, so the inverted mask goes in and the caller's mask comes back.
    """
    from eureka.S3_data_reduction import background

    shipped = background.fitbg

    def fitbg(dataim, meta, mask, x1, x2, deg=1, **keywords):
        if deg is None or deg >= 0:
            return shipped(dataim, meta, mask, x1, x2, deg=deg, **keywords)
        return shipped(dataim, meta, np.logical_not(mask), x1, x2, deg=deg, **keywords)[0], mask

    background.fitbg = fitbg


def main() -> None:
    """Run the stage named on the command line."""
    run, det, stage, arm = pathlib.Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
    grid = sys.argv[5] if len(sys.argv) > 5 else ""
    if arm not in ("shipped", "gain", "both") or (stage >= 4 and grid not in SPECTRUM):
        raise SystemExit(__doc__)
    ncpu = len(os.sched_getaffinity(0))
    label, ecf_dir = write_control_file(run, det, stage, arm, grid, ncpu)
    if stage == 4:  # the limb-darkening grid point of the published stellar parameters, as the survey driver fetches it
        subprocess.run(
            [
                sys.executable,
                "-I",
                str(DRIVER / "prefetch_ld.py"),
                str(LD_DATA),
                "stagger",
                "-0.17",
                "6371",
                "4.1811",
                "JWST_NIRSpec_G395H",
            ],
            check=True,
            timeout=1800,
        )
    if stage == 3:
        restore_whole_frame_background()
    if stage == 3 and arm != "shipped":
        sys.path.insert(0, str(DRIVER))
        import reduce

        reduce.repair_gain_map_cut()
        if arm == "both":
            reduce.repair_median_frame_clip()
    module, name = STAGES[stage]
    getattr(importlib.import_module(module), name)(label, ecf_path=ecf_dir)


if __name__ == "__main__":
    main()
