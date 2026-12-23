"""Make the WASP-107b F322W2 spectra that raw_reading_noise_steps.py reads, in a copy of the reduction.

Versions of one run: "standard" keeps the shipped Stage 1 and extracts without (none) and with (row) the row-by-row step
of Stage 3. "amplifier" replaces the reference-pixel step by the row-by-row, odd/even by amplifier step (ROEBA) on every
raw reading. "rawrow" keeps the reference-pixel step and adds only the row part of ROEBA.
Usage: python <this file> <folder> <version>, with PYTHONPATH=<folder>/<version>/code/reduction_pipeline.
<folder>/<version> holds a copy of code/ with links to the raw files, the reference files and the orbit; <folder>/out
exists. Only files under <folder> are written or deleted. It is a tidied copy of the script that made the spectra; only
its noise step has been run, against the original's.
"""

import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

TARGET, DETECTOR = "WASP-107b_F322W2", "nrcalong"
AMPLIFIER_COLUMNS = 512
REFERENCE_ROWS = 4  # at the bottom of the subarray
SKY_COLUMNS = slice(1846, 2044)  # unlit in F322W2
BLOCK = 16  # integrations at a time, for memory
DO_NOT_USE = 1
SAVED = ("time", "wave_1d", "x", "optspec", "opterr", "medflux")


def remove_noise(data: np.ndarray, bad: np.ndarray, *, by_amplifier: bool) -> None:
    """Subtract the noise in place from data [integration, group, row, column]; bad pixels stay out of the medians."""
    if data.shape[-1] != 4 * AMPLIFIER_COLUMNS:
        raise ValueError(f"expected {4 * AMPLIFIER_COLUMNS} columns, got {data.shape}")
    for start in range(0, data.shape[0], BLOCK):
        part = data[start : start + BLOCK]
        masked = np.where(bad[start : start + BLOCK], np.nan, part)
        for first in range(0, 4 * AMPLIFIER_COLUMNS, AMPLIFIER_COLUMNS) if by_amplifier else ():
            for parity in (0, 1):
                columns = slice(first + parity, first + AMPLIFIER_COLUMNS, 2)
                level = np.nanmedian(masked[:, :, :REFERENCE_ROWS, columns], axis=(2, 3))[:, :, None, None]
                part[..., columns] -= level
                masked[..., columns] -= level
        level = np.nanmedian(masked[..., SKY_COLUMNS], axis=-1)
        if not np.isfinite(level).all():
            raise ValueError("a row has no good sky pixel")
        part -= level[..., None]


def replace_reference_step(version: str) -> None:
    """Make the pipeline's reference-pixel step remove the noise of this version."""
    from jwst.refpix.refpix_step import RefPixStep
    from stdatamodels.jwst import datamodels

    shipped = RefPixStep.process

    def process(self, step_input):
        if version == "rawrow":
            model = shipped(self, step_input)
        else:
            model = self.prepare_output(step_input, open_as_type=datamodels.RampModel)
        data = np.array(model.data)
        light = np.ones(data.shape[-2:], bool)
        light[:REFERENCE_ROWS] = False  # reference pixels are flagged but used
        bad = ((np.asarray(model.pixeldq) & DO_NOT_USE) != 0) & light
        remove_noise(
            data, bad[None, None] | ((np.asarray(model.groupdq) & DO_NOT_USE) != 0), by_amplifier=version == "amplifier"
        )
        model.data = data
        model.meta.cal_step.refpix = "COMPLETE"
        return model

    RefPixStep.process = process


def main() -> None:
    """Run Stages 1-3 of one version and save its extracted spectra."""
    folder, version = Path(sys.argv[1]).resolve(), sys.argv[2]
    if version not in ("standard", "amplifier", "rawrow"):
        raise ValueError(f"unknown version {version!r}: use standard, amplifier or rawrow")
    os.chdir(folder / version / "code/reduction_pipeline")
    import nircam_rows
    import reduce as driver

    top = Path(driver.topdir_of(TARGET))
    if not top.is_relative_to(folder):
        raise ValueError(f"{top} is outside {folder}")
    if version != "standard":
        replace_reference_step(version)
    row_step = nircam_rows.repair_row_noise
    driver.run_stage(TARGET, DETECTOR, 1)
    driver.run_stage(TARGET, DETECTOR, 2)
    shutil.rmtree(top / driver.newest_dir(top, DETECTOR, "Stage1"))
    for name in ("none", "row") if version == "standard" else (version,):
        nircam_rows.repair_row_noise = row_step if name == "row" else (lambda *_: None)
        driver.run_stage(TARGET, DETECTOR, 3)
        newest = max((top / DETECTOR / "Stage3").glob("S3_*"), key=lambda path: path.stat().st_mtime)
        (spectra,) = newest.glob("*/S3_*_SpecData.h5")
        with h5py.File(spectra) as file:
            np.savez_compressed(folder / f"out/{name}_spec.npz", **{key: file[key][:] for key in SAVED})
    shutil.rmtree(top / driver.newest_dir(top, DETECTOR, "Stage2"))


if __name__ == "__main__":
    main()
