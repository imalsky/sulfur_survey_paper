"""Make the WASP-107b NRS1 spectra that nrs1_readings_and_aperture.py reads, in a copy of the reduction.

Stage 1 runs once. Its ramps are fitted with all 20 groups, groups 1-10 and groups 11-20, and each set goes through
Stages 2-3 at several half-widths. Usage: python <this file> <folder>. <folder>/tree holds a copy of code/ with links to
the raw NRS1 files, the reference files and the orbit, and <folder>/out exists. Only files under <folder> are written or
deleted. This is a tidied copy of the script that made the spectra; it has not been run itself.
"""

import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

FOLDER = Path(sys.argv[1]).resolve()
DRIVER = FOLDER / "tree/code/reduction_pipeline"
sys.path.insert(0, str(DRIVER))
os.chdir(DRIVER)

import reduce as driver  # noqa: E402  (the copy's driver, found through the line above)
from eureka.S1_detector_processing import ramp_fitting, s1_process  # noqa: E402
from jwst.gain_scale.gain_scale_step import GainScaleStep  # noqa: E402

TARGET, DETECTOR = "WASP-107b_G395H", "nrs1"
GROUPS = {"early": (0, 9), "late": (10, 19)}  # first and last group, from 0
HALF_WIDTHS = {"all": (4, 3, 6, 8), "early": (4, 6), "late": (4, 6)}
SEGMENTS = 3
WIDTH_LINE = "spec_hw             4 "
rates = {arm: [] for arm in HALF_WIDTHS}
fit_ramps = ramp_fitting.Eureka_RampFitStep.process
save_product = s1_process.EurekaS1Pipeline.save_model


def fit_every_arm(self, model):
    """Fit the ramps as shipped, and keep the rates of each part of the ramp."""
    parts = {arm: model.copy() for arm in GROUPS}
    result = fit_ramps(self, model)
    for arm, part in parts.items():
        self.firstgroup, self.lastgroup = GROUPS[arm]
        rates[arm].append(GainScaleStep.call(fit_ramps(self, part)[1]))
    self.firstgroup = self.lastgroup = None
    return result


def keep_rates(self, model, suffix=None, *args, **kwargs):
    """Hold the rates per integration in memory instead of writing them."""
    if suffix == "rateints":
        rates["all"].append(model.copy())
        return None
    return save_product(self, model, suffix, *args, **kwargs)


def newest(top: Path, stage: str, *half_width: int) -> Path:
    """Return the newest folder of a stage."""
    return top / driver.newest_dir(top, DETECTOR, stage, *half_width)


ramp_fitting.Eureka_RampFitStep.process = fit_every_arm
s1_process.EurekaS1Pipeline.save_model = keep_rates
top = Path(driver.topdir_of(TARGET))
if not top.is_relative_to(FOLDER):
    raise SystemExit(f"{top} is outside {FOLDER}: the driver is not the copy")
driver.run_stage(TARGET, DETECTOR, 1)
if any(len(models) != SEGMENTS for models in rates.values()):
    raise SystemExit(f"expected {SEGMENTS} segments per arm: { {arm: len(models) for arm, models in rates.items()} }")
names = [path.name.replace("_uncal", "_rateints") for path in sorted((top / "uncal").glob("*nrs1_uncal.fits"))]
stage1, template = newest(top, "Stage1"), DRIVER / "templates/nirspec/S3.ecf"
control = template.read_text()
if WIDTH_LINE not in control:
    raise SystemExit(f"{template} has no line {WIDTH_LINE!r}")
for arm, widths in HALF_WIDTHS.items():
    folders = []
    for name, model in zip(names, rates[arm], strict=True):
        model.save(str(stage1 / name))
        driver.run_stage(TARGET, DETECTOR, 2)
        (stage1 / name).unlink()
        folders.append(newest(top, "Stage2"))
    for folder in set(folders) - {folders[-1]}:
        for path in folder.glob("*calints.fits"):
            shutil.move(path, folders[-1])
        shutil.rmtree(folder)
    for width in widths:
        template.write_text(control.replace(WIDTH_LINE, f"spec_hw             {width} "))
        driver.run_stage(TARGET, DETECTOR, 3)
        stage3 = newest(top, "Stage3", 4)  # the folder carries the target's nominal half-width
        with h5py.File(next(stage3.glob("*/S3_*_SpecData.h5"))) as file:
            spectra = {name: file[name][:].astype(np.float32) for name in ("optspec", "opterr", "stdspec", "medflux")}
            np.savez_compressed(
                FOLDER / f"out/{arm}_hw{width}_spec.npz", time=file["time"][:], wave=file["wave_1d"][:], **spectra
            )
        shutil.rmtree(stage3)
    template.write_text(control)
    shutil.rmtree(folders[-1])
