"""Constants and builders of fake Stage 3-5 products shared by the driver tests."""

import json

import h5py
import numpy as np
import pandas as pd
import reduce

N_INT = 465
EVENT = 270
N_REMOVED = 3
REVISION = reduce.revision_of("WASP-15b")  # a G395H visit
LISTED = [{"first_integration": EVENT, "n_removed": N_REMOVED, "source": "test"}]


def stage3(topdir, det: str, width: np.ndarray) -> None:
    """Write a finished Stage 3 run of the current revision, with the given centroid widths."""
    run = topdir / det / "Stage3" / "S3_test_run1"
    (run / "ap4_bg8").mkdir(parents=True)
    with h5py.File(run / "ap4_bg8" / "S3_test_SpecData.h5", "w") as f:
        f["centroid_sy"] = width
    (run / reduce.STAGE3_COMPLETE).write_text(json.dumps({"stage3_revision": REVISION, "masked_columns": []}) + "\n")


def stage4(topdir, det: str, variant: str, time: np.ndarray, flux: np.ndarray) -> None:
    """Write a Stage 4 light-curve file: the given white flux, two channels, errors of 1e-3, nothing masked."""
    run = topdir / det / f"Stage4_{variant}" / "S4_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    with h5py.File(run / "S4_test_LCData.h5", "w") as f:
        f["time"], f["flux_white"] = time, flux
        f["err"], f["err_white"] = np.full((2, time.size), 1e-3), np.full(time.size, 1e-3)
        f["mask"], f["mask_white"] = np.zeros((2, time.size), np.int8), np.zeros(time.size, np.int8)


def settings(events: list) -> dict:
    """Return the settings of a test target on nrs1 with the given tilt events."""
    return {
        "detector": "nrs1",
        "label": "test_nrs1",
        "target": "Test-1b",
        "tilt_events": events,
        "period": 4.0,
        "nwalkers": 50,
        "nsteps": 3000,
        "white_nsteps": 0,
        "nburn": 1000,
        "t0_bjd": 2460000.6,
        "t14_h": 2.4,
        "a_rs": 11.0,
        "inc": 87.0,
        "rp_rs": 0.1,
        "a_lo_frac": 0.6,
        "a_hi_frac": 1.4,
        "inc_lo": 75.0,
        "inc_hi": 90.0,
        "template_set": "nirspec",
        "stage3_revision": REVISION,
        "start_trim_s": 0,
        "spot_windows": [],
        "removed_integrations": [],
        "fixed_orbit": False,
        "ramp": False,
        "ramp_source": "",
        "noise_gp": False,
        "trace_terms": False,
    }


NO_BASELINE_TERMS = {"ramp": False, "source": "", "noise_gp": False, "trace_terms": False, "start_trim_s": 0}


def write_chain(path, flat: np.ndarray, names: list) -> None:
    """Write an emcee sample file with one column of flat per parameter name."""
    with h5py.File(path, "w") as f:
        f["sample"] = np.arange(flat.shape[0])
        for k, name in enumerate(names):
            f[name] = flat[:, k]


KEPT = 200  # kept steps per walker of the fake channel chains


def fake_stage5(topdir, variant: str, rp: np.ndarray, err: np.ndarray, lo: np.ndarray, hi: np.ndarray, rng) -> None:
    """Write fake channel fits and chains of one Stage 5 grid, one channel per bin."""
    np.savetxt(topdir / "nrs1" / f"bins_{variant}.txt", np.column_stack([lo, hi]), fmt="%.6f")
    run = topdir / "nrs1" / f"Stage5_{variant}" / "chunk00" / "S5_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    for ch in range(rp.size):
        pd.DataFrame(
            {
                "Parameter": ["rp", "scatter_mult"],
                "16th": [rp[ch] - err[ch], 0.9],
                "50th": [rp[ch], 1.0],
                "84th": [rp[ch] + err[ch], 1.1],
            }
        ).to_csv(run / f"S5_emcee_fitparams_ch{ch:02d}.csv", index=False)
        write_chain(run / f"S5_emcee_samples_ch{ch:02d}.h5", rng.standard_normal((KEPT * 50, 2)), ["rp", "c0"])
