"""The trial's limits: the same spectrum passes, and a shift, a slope or a wrong error beyond them does not."""

import numpy as np
import pandas as pd
import pytest
import trial_check as c


def spectrum(depth, err):
    wave = np.linspace(3.0, 5.0, 21)
    rp = np.sqrt(depth * 1e-6)
    e = err * 1e-6 / (2 * rp)
    bins = {"wave": wave, "wave_low": wave - 0.05, "wave_hig": wave + 0.05}
    return pd.DataFrame(bins | {"rp/rs": rp, "rp/rs_err_low": e, "rp/rs_err_hih": e})


@pytest.mark.parametrize(
    ("shift", "slope", "err", "broken"),
    [
        (0.0, 0.0, 100.0, []),
        (40.0, 0.0, 100.0, []),
        (60.0, 0.0, 100.0, ["mean shift", "median shift"]),
        (0.0, 45.0, 100.0, ["slope shift"]),  # the slope's error is 100 / sqrt(sum of (wave - mean)^2) = 36 ppm/um
        (0.0, 0.0, 130.0, ["error ratio"]),
    ],
)
def test_limits(shift, slope, err, broken):
    ones = np.ones(21)
    old = spectrum(20000 * ones, 100 * ones)
    new = spectrum(20000 + shift + slope * np.linspace(-1, 1, 21), err * ones)
    _, found = c.spectrum_problems(new, old, [0.0, 10.0])
    assert [f[: len(b)] for f, b in zip(found, broken, strict=True)] == broken


def test_other_bins_and_one_bin_far_off_are_refused():
    old = spectrum(20000 * np.ones(21), 100 * np.ones(21))
    assert c.spectrum_problems(old.iloc[1:], old, [0.0, 10.0])[1]
    assert c.spectrum_problems(old.assign(wave_hig=old["wave_hig"] + 1e-3), old, [0.0, 10.0])[1]
    depth = 20000 * np.ones(21)
    depth[4] += 400
    assert "a bin's shift" in c.spectrum_problems(spectrum(depth, 100 * np.ones(21)), old, [0.0, 10.0])[1][0]


def test_the_orbit_must_be_one_and_set_by_every_detector():
    shared = {
        "a_rs": 11.4, "a_err": 0.01, "b": 0.44, "b_err": 0.002, "inc": 87.8, "chi2_rise": 3.0, "chi2_rise_dof": 2,
        "set_by": {"A d": {}, "A_SOSS order1": {}},
    }  # fmt: skip
    entry = {"a_rs": 11.4, "inc": 87.8}
    orbits = {v: {"planet_orbit": shared, "detectors": {"d": entry}} for v in ("A", "A_SOSS")}
    setting = ["A_SOSS order1", "A d"]
    assert c.orbit_problems(orbits, setting)[1] == []
    assert c.orbit_problems(orbits, [*setting, "A_MIRI_LRS mirimage"])[1]
    assert c.orbit_problems(
        orbits | {"A": {"planet_orbit": shared, "detectors": {"d": entry | {"inc": 87.0}}}}, setting
    )[1]
    apart = shared | {"chi2_rise": 40.0}
    assert "probability" in c.orbit_problems({"A": {"planet_orbit": apart, "detectors": {}}}, setting)[1][0]


@pytest.mark.parametrize(
    ("held", "free", "wrong"),
    [
        (87.8, "rp c0 c1 scatter_mult r0 r1 ypos ywidth A m", ""),
        (87.7, "rp c0 c1 scatter_mult r0 r1 ypos ywidth A m", "holds inc"),
        (87.8, "rp c0 c1 scatter_mult r0 r1", "free terms"),
    ],
)
def test_a_fit_without_the_orbit_or_a_term_of_the_recipe_is_found(tmp_path, held, free, wrong):
    run = tmp_path / "chunk00" / "S5_x_run1" / "ap5_bg11"
    run.mkdir(parents=True)
    (run / "S5_fit_par.epf").write_text(
        f"# text\nt0 0.5 'fixed' 0 10 U\ninc {held} 'fixed' 0 90 U\na 11.4 'fixed' 1 100 U\n"
    )
    pd.DataFrame({"Parameter": free.split()}).to_csv(run / "S5_emcee_fitparams_ch0.csv")
    s = {"tilt_events": [], "ramp": True, "trace_terms": True, "noise_gp": True}
    entry = {"a_rs": 11.4, "inc": 87.8, "t0_bmjd": 60000.5, "time_offset": 60000.0}
    found = c.fit_problems(tmp_path, s, entry)
    assert len(found) == bool(wrong)
    assert all(wrong in f for f in found)
