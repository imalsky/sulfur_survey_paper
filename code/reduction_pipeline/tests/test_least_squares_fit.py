"""The least-squares fits of the binned light curves, and the check of the sampled science spectrum against them."""

import json

import batman
import compare
import h5py
import numpy as np
import pandas as pd
import pytest
import reduce
from driver_helpers import EVENT, LISTED, N_INT, N_REMOVED, NO_BASELINE_TERMS, settings
from least_squares_fit import fit_channels, fit_light_curve

T0 = 60325.6
ORBIT = {"t0": T0, "per": 4.0, "a": 11.0, "inc": 87.0}
U = np.array([0.1, 0.2])
RP = np.array([0.1, 0.103])
STEP = -2e-3
NOISE = 3e-4


def light_curve(t: np.ndarray, rp: float) -> np.ndarray:
    """Return a transit on a sloped baseline, from batman directly."""
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = T0, ORBIT["per"], ORBIT["a"], ORBIT["inc"], 0.0, 90.0
    q.rp, q.limb_dark, q.u = rp, "quadratic", list(U)
    return batman.TransitModel(q, t).light_curve(q) * 5e4 * (1 + 3e-3 * (t - T0))


def visit(tmp_path) -> dict:
    """Write noiseless light curves with a tilt step, wild points wherever nothing may be fitted; return settings."""
    t = np.linspace(T0 - 0.1, T0 + 0.1, N_INT)
    flux = np.array([light_curve(t, rp) for rp in RP]) * np.where(np.arange(N_INT) >= EVENT, 1 + STEP, 1.0)
    mask = np.zeros(flux.shape, np.int8)
    mask[1, 40] = 1
    flux[1, 40] *= 3
    flux[:, EVENT : EVENT + N_REMOVED] *= 0.9
    flux[:, 60:70] *= 1.01  # a spot crossing
    run = tmp_path / "nrs1" / "Stage4_sci" / "S4_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    with h5py.File(run / "S4_test_LCData.h5", "w") as f:
        f["time"], f["data"], f["err"], f["mask"] = t, flux, np.full(flux.shape, 5e4 * NOISE), mask
        f["err_white"], f["mask_white"] = np.full(N_INT, 1.0), np.zeros(N_INT, np.int8)
        f["exotic-ld_quad"] = np.tile(U, (2, 1))
    np.savetxt(tmp_path / "nrs1" / "bins_sci.txt", [[3.0, 3.1], [3.1, 3.2]])
    window = {"start_bmjd": t[60], "end_bmjd": t[69], "source": "test"}
    return settings(LISTED) | {"spot_windows": [window]}


def test_known_depths_are_recovered(tmp_path):
    """The slope, the tilt step, the masked point and every removed integration leave the known radii exact."""
    s = visit(tmp_path)
    white = {"time_offset": 60325.0, "t0_bmjd": T0, "a_rs": ORBIT["a"], "inc": ORBIT["inc"], "rp": 0.1}
    orbit = {"detectors": {"nrs1": white | {"baseline": NO_BASELINE_TERMS}}}
    fits = fit_channels(s, tmp_path, "sci", orbit)
    np.testing.assert_allclose(fits["rp"], RP, atol=1e-8)
    assert fits[["wave_low", "wave_hig"]].to_numpy().tolist() == [[3.0, 3.1], [3.1, 3.2]]
    for term in ("ramp", "noise_gp", "trace_terms"):
        with pytest.raises(ValueError, match="use the sampled fits"):
            fit_channels(s | {term: True}, tmp_path, "sci", orbit)


def test_errors_match_the_scatter_of_repeated_fits():
    """Errors given too small by half are scaled by the residuals, so the depths of 300 noise draws scatter by them."""
    t = np.linspace(T0 - 0.1, T0 + 0.1, N_INT)
    clean, rng = light_curve(t, RP[0]), np.random.default_rng(3)
    fits = np.array(
        [
            fit_light_curve(
                t, clean * (1 + NOISE * rng.standard_normal(N_INT)), np.full(N_INT, 5e4 * NOISE / 2), ORBIT, U, []
            )
            for _ in range(300)
        ]
    )
    pulls = (fits[:, 0] - RP[0]) / fits[:, 1]
    assert abs(pulls.mean()) < 0.2  # 3.5 standard errors
    assert pulls.std() == pytest.approx(1.0, abs=0.15)  # 3.7 standard errors
    assert fits[:, 2].mean() == pytest.approx(2.0, rel=0.02)


def five_channels() -> pd.DataFrame:
    """Return five equal fitted channels, 0.1 um apart."""
    lo = 3.0 + 0.1 * np.arange(5)
    return pd.DataFrame(
        {"ch": range(5), "rp": 0.1, "err_lo": 1e-4, "err_hi": 1e-4, "wave_low": lo, "wave_hig": lo + 0.1}
    )


@pytest.mark.parametrize(
    ("shift", "ratio", "refused"),
    [
        (0.24, 1.0, False),
        (0.26, 1.0, True),
        (-0.26, 1.0, True),
        (0.0, 1.09, False),
        (0.0, 1.11, True),
        (0.0, 0.91, False),
        (0.0, 0.89, True),
        (np.nan, 1.0, True),
    ],
)
def test_a_sampled_spectrum_off_its_best_fit_is_refused(shift, ratio, refused):
    """One channel of five whose sampled radius or error is off stops the spectrum, with the channel named."""
    best, sampled = five_channels(), five_channels()
    best.loc[2, ["err_lo", "err_hi"]] = 1e-4 * ratio
    sampled.loc[2, "rp"] = 0.1 + shift * 1e-4
    if refused:
        with pytest.raises(ValueError, match=r"channels \['2 \("):
            compare.check_science_fit("nrs1", sampled, best)
    else:
        assert compare.check_science_fit("nrs1", sampled, best)["largest_shift_sigma"] == pytest.approx(shift)


@pytest.mark.parametrize(("end_shift", "refused"), [(0.15, False), (-0.15, False), (0.17, True), (-0.17, True)])
def test_a_sampled_spectrum_that_tilts_against_its_best_fit_is_refused(end_shift, refused):
    """Shifts that grow with wavelength, each inside a channel's limit, stop the spectrum by their slope."""
    best, sampled = five_channels(), five_channels()
    pattern = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])  # the slope is end_shift * sqrt(2.5) of its error
    sampled["rp"] += end_shift * 1e-4 * pattern
    if refused:
        with pytest.raises(ValueError, match="tilts against its least-squares fits"):
            compare.check_science_fit("nrs1", sampled, best)
    else:
        got = compare.check_science_fit("nrs1", sampled, best)["slope_sigma"]
        assert got == pytest.approx(end_shift * np.sqrt(2.5))


@pytest.mark.parametrize("ramp", [False, True])
def test_only_a_ramp_visit_samples_the_published_bins(tmp_path, monkeypatch, ramp):
    (tmp_path / "logs").mkdir()
    (tmp_path / "nrs1").mkdir()
    np.savetxt(tmp_path / "nrs1" / "bins_pub.txt", [[3.0, 3.1], [3.1, 3.2]])
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {"nrs1": {"steps": []}}, "planet_orbit": {}}))
    monkeypatch.setattr(reduce, "require_repaired_eureka", lambda: None)
    monkeypatch.setattr(reduce, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(reduce, "detectors", lambda _t: ["nrs1"])
    monkeypatch.setattr(reduce, "load_settings", lambda _t, _d: settings([]) | {"ramp": ramp, "not_compared": ""})
    monkeypatch.setattr(reduce, "channel_fit", lambda *_a: {})
    monkeypatch.setattr(reduce, "render_s5", lambda *_a: (_ for _ in ()).throw(RuntimeError("sampler started")))
    if ramp:
        with pytest.raises(RuntimeError, match="sampler started"):
            reduce.run_s5("Test-1b", "pub")
    else:
        reduce.run_s5("Test-1b", "pub")
        with pytest.raises(FileNotFoundError):  # the science grid is always sampled; this one has no bins file
            reduce.run_s5("Test-1b", "sci")
