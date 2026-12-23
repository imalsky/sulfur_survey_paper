"""Run the driver's background step on synthetic frames in the exoTEDRF interpreter, for test_soss.py.

usage: exotedrf_background.py YAML OUT.npz

YAML is a rendered SOSS configuration whose background model has a step. The frames are that model, times SCALES[0]
left of the step and SCALES[1] right of it, so a perfect subtraction leaves noise. OUT gets the medians left at the
group level (Stage 1) and the integration level (Stage 2), and the messages of check_signature's refusals.
"""

import sys
from pathlib import Path

import numpy as np
from exotedrf import stage1
from exotedrf.utils import parse_config
from jwst import datamodels

sys.dont_write_bytecode = True
import soss_stage123 as driver  # noqa: E402  (after the setting above)

SCALES = (0.85, 0.79)
STEP = 700  # column
NOISE = 1e-3
N_INT, N_GROUP = 6, 2


class NoOneOverF:
    """Stand in for the 1/f step, which shares a run_stage1 group with the group-level background step."""

    def __init__(self, results, **_):
        self.results = results

    def run(self, **_):
        """Return the frames as they came."""
        return self.results


def named(model):
    """Give a model the names exoTEDRF reads."""
    model.meta.filename = "jw00000000000_00000_00000-seg001_nis_x.fits"
    model.meta.exposure.segment_number = 1
    model.meta.instrument.name = "NIRISS"
    return model


def refusal(stage, kwargs):
    """Return check_signature's message, or an empty string when it accepts the keywords."""
    try:
        driver.check_signature(driver.stage_function(stage), kwargs)
    except TypeError as e:
        return str(e)
    return ""


def main() -> None:
    """Subtract the background at both levels and save what is left."""
    c = parse_config(sys.argv[1])
    background = np.load(c["soss_background_file"])
    truth = background * np.where(np.arange(background.shape[1]) < STEP, *SCALES)
    rng = np.random.default_rng(4)
    stage1.OneOverFStep = NoOneOverF
    left, refused = [], []
    for stage, shape in ((1, (N_INT, N_GROUP)), (2, (N_INT,))):
        kwargs = driver.stage_kwargs(stage, c)
        refused.append(refusal(stage, kwargs))
        refused.append(refusal(stage, {**kwargs, "BackgroundStep": {"diferential": True}}))
        refused.append(refusal(stage, {**kwargs, "BackgroundStp": {"differential": True}}))
        data = (truth + NOISE * rng.standard_normal((*shape, *truth.shape))).astype(np.float32)
        model = named(datamodels.RampModel(data) if stage == 1 else datamodels.CubeModel(data))
        step = "OneOverFStep" if stage == 1 else "BackgroundStep"
        (result,) = driver.run_groups(stage, [[step]], [model], kwargs)
        left.append(np.median(result.data.reshape(-1, *truth.shape), axis=0))
    refused.append(refusal(3, {**driver.stage_kwargs(3, c), "BackgroundStep": {"differential": True}}))
    np.savez(Path(sys.argv[2]), left=left, truth=truth, refused=refused)


if __name__ == "__main__":
    main()
