"""Put a transit beside a star of constant light through the driver's Stage 2 steps, for test_soss.py.

usage: exotedrf_field_stars.py OUT.npz   (in the exoTEDRF interpreter)

The frames hold a target trace that dims, a star's light in the rows the 1/f step reads, and noise. The step runs once
as Stage 1 does, then again inside the driver's reduce_cubes. OUT gets the change of the depth in the target's box,
ppm, against the same frames without the star: with the star left in, and with it subtracted.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from exotedrf import stage1
from jwst import datamodels

sys.dont_write_bytecode = True
import soss_stage123 as driver  # noqa: E402  (after the setting above)

N_INT, FIRST, LAST = 24, 6, 18  # integrations, and those in transit
DEPTH = 0.02
ROW, HALF_BOX = 60, 17  # the target's trace, and half its extraction box
TARGET, STAR, NOISE = 50.0, 1.0, 0.3  # DN/s in a pixel


def frames(star: float) -> tuple[list[datamodels.CubeModel], np.ndarray]:
    """Return one segment's cube, always with the same noise, and its white light curve."""
    rng = np.random.default_rng(12)
    light = np.ones(N_INT, dtype=np.float32)
    light[FIRST:LAST] -= DEPTH
    trace = np.zeros((256, 2048), dtype=np.float32)
    trace[ROW - 12 : ROW + 13] = TARGET
    cube = trace * light[:, None, None] + star * star_image() + NOISE * rng.standard_normal((N_INT, 256, 2048))
    model = datamodels.CubeModel(cube.astype(np.float32))
    model.meta.filename = "jw00000000000_00000_00000-seg001_nis_x.fits"
    model.meta.exposure.segment_number = 1
    model.meta.instrument.name = "NIRISS"
    model.meta.subarray.name = "SUBSTRIP256"
    return [model], light


def star_image() -> np.ndarray:
    """Return the star's light: a band beside the target's box."""
    image = np.zeros((256, 2048))
    image[ROW + 40 : ROW + 70] = STAR
    return image


def depth(star: float, image: np.ndarray | None) -> float:
    """Return the target's depth, ppm, after both 1/f steps."""
    models, light = frames(star)
    column = np.arange(2048)
    rows = {f"ypos o{k}": np.full(2048, float(row)) for k, row in ((1, ROW), (2, 200), (3, 230))}
    centroids = pd.DataFrame({"xpos": column} | rows)
    centroids.to_csv("centroids.csv", index=False)
    np.save("light.npy", light)
    ends = [FIRST, LAST - N_INT]
    models = stage1.oneoverfstep_scale(models, baseline_ints=ends, save_results=False, timeseries=light,
                                       centroids=centroids, method="achromatic")  # fmt: skip
    kwargs = {"mode": "NIRISS/SOSS", "baseline_ints": ends, "save_results": False, "soss_timeseries": "light.npy",
              "centroids": "centroids.csv", "oof_method": "scale-achromatic",
              "skip_steps": [s for s in driver.STAGE2_STEPS if s != "OneOverFStep"]}  # fmt: skip
    (model,) = driver.reduce_cubes(models, image, kwargs)
    flux = np.asarray(model.data, dtype=np.float64)[:, ROW - HALF_BOX : ROW + HALF_BOX + 1].sum(axis=(1, 2))
    out = np.r_[flux[:FIRST], flux[LAST:]].mean()
    return float(1 - flux[FIRST:LAST].mean() / out) * 1e6


def main() -> None:
    """Compare the depths."""
    alone = depth(0.0, None)
    np.savez(Path(sys.argv[1]), left_in=depth(1.0, None) - alone, subtracted=depth(1.0, star_image()) - alone)


if __name__ == "__main__":
    main()
