"""The white-light fit: tilt-event screens, the ramp, and the chain-length floor."""

import json

import compare
import emcee
import numpy as np
import pandas as pd
import pytest
import reduce
import white_fit
from astropy.table import Table
from driver_helpers import EVENT, KEPT, LISTED, N_INT, REVISION, fake_stage5, settings, stage3, write_chain


def test_step_sigma_scores_a_jump_and_not_a_trend():
    rng = np.random.default_rng(1)
    noise = rng.standard_normal(N_INT)
    # 0.5 sigma_pt per integration: a plain difference of two block medians would score it 13
    trend = 0.5 * np.arange(N_INT)
    sigma = white_fit.step_sigma(trend + noise)
    assert np.isnan(sigma[: 2 * white_fit.SCREEN_WINDOW]).all()
    assert np.nanmax(sigma) < 6.0
    jump = 8.0
    sigma = white_fit.step_sigma(trend + noise + jump * (np.arange(N_INT) >= EVENT))
    assert abs(int(np.nanargmax(sigma)) - EVENT) <= 2
    # At the jump itself a jump of J sigma_pt scores J / sqrt(5 / W), within the noise of the medians.
    assert sigma[EVENT] == pytest.approx(jump / np.sqrt(5.0 / white_fit.SCREEN_WINDOW), rel=0.2)
    with pytest.raises(ValueError, match="no point-to-point scatter"):  # a flat series has no significance
        white_fit.step_sigma(trend)


def test_tilt_screen_stops_on_an_unlisted_step_only(tmp_path):
    rng = np.random.default_rng(2)
    stage3(tmp_path, "nrs1", rng.standard_normal(N_INT) + 10.0 * (np.arange(N_INT) >= EVENT))
    with pytest.raises(ValueError, match="lists no tilt event"):
        white_fit.tilt_screen(tmp_path, "nrs1", [], REVISION)
    found = white_fit.tilt_screen(tmp_path, "nrs1", LISTED, REVISION)
    assert found["listed_event_sigma"][0] > white_fit.WIDTH_SIGMA
    assert found["largest_unlisted_sigma"] < white_fit.WIDTH_SIGMA


def test_residual_screen_stops_on_a_step_the_model_lacks(tmp_path):
    rng = np.random.default_rng(5)
    time = 60000.0 + np.arange(N_INT) * 0.00074
    flux = 1.0 + 150e-6 * rng.standard_normal(N_INT)
    for name, step in (("clean", 0.0), ("stepped", -0.0026)):
        (tmp_path / name).mkdir()
        Table({"time": time, "lcdata": flux + step * (np.arange(N_INT) >= EVENT), "model": np.ones(N_INT)}).write(
            tmp_path / name / "S5_test_ap4_bg8_Table_Save_white.txt", format="ascii.ecsv"
        )
    clean = white_fit.residual_screen(str(tmp_path / "clean"), "nrs1", 0.0, [])
    assert clean["largest_sigma"] < 6.0
    assert time[0] <= clean["t_bmjd"] <= time[-1]
    assert not clean["cleared"]
    with pytest.raises(ValueError, match="white-light residuals step"):
        white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1", 0.0, [])
    at = float(time[EVENT])
    for cleared in (
        [{"bmjd": at + 0.1, "max_sigma": 1e3, "source": "x"}],  # listed elsewhere in time
        [{"bmjd": at, "max_sigma": 7.5, "source": "x"}],
    ):  # larger than listed
        with pytest.raises(ValueError, match="white-light residuals step"):
            white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1", 0.0, cleared)
    kept = white_fit.residual_screen(
        str(tmp_path / "stepped"), "nrs1", 0.0, [{"bmjd": at, "max_sigma": 1e3, "source": "x"}]
    )
    assert kept["cleared"]
    assert kept["largest_sigma"] > white_fit.RESIDUAL_SIGMA
    assert kept["largest_unlisted_sigma"] < white_fit.RESIDUAL_SIGMA
    # A cleared step must not hide a second, smaller step that is not listed.
    (tmp_path / "two").mkdir()
    second = EVENT // 2
    i = np.arange(N_INT)
    Table(
        {"time": time, "lcdata": flux - 0.0026 * (i >= EVENT) - 0.0015 * (i >= second), "model": np.ones(N_INT)}
    ).write(tmp_path / "two" / "S5_test_ap4_bg8_Table_Save_white.txt", format="ascii.ecsv")
    with pytest.raises(ValueError, match="white-light residuals step"):
        white_fit.residual_screen(str(tmp_path / "two"), "nrs1", 0.0, [{"bmjd": at, "max_sigma": 1e3, "source": "x"}])


def test_a_ramp_without_a_source_is_refused(monkeypatch):
    table = reduce.load_targets()
    table["WASP-39b_MIRI_LRS"]["ramp_source"] = " "
    monkeypatch.setattr(reduce, "load_targets", lambda: table)
    with pytest.raises(ValueError, match="ramp = true needs a ramp_source"):
        reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")


def test_a_white_light_ramp_rate_at_its_bound_is_refused(monkeypatch):
    """r1 is checked as a/R* is, on a fixed-orbit visit too (HD 209458b MIRI has a ramp and a fixed orbit)."""
    s = {
        "target": "T",
        "detector": "mirimage",
        "rp_rs": 0.1,
        "rp_check_frac": 0.1,
        "fixed_orbit": True,
        "ramp": True,
        "ramp_source": "test",
        "screen_cleared": [],
        "noise_gp": True,
        "trace_terms": True,
        "start_trim_s": 1800,
    }
    held = {"noise_gp": True, "trace_terms": True, "start_trim_s": 1800}
    est = {"r0": {"median": 1e-3}, "r1": {"median": 50.0}}
    result = {"rp": 0.1, "chain_over_tau": 40.0, "slowest_gated": "rp", "estimates": est}
    tags = []
    monkeypatch.setattr(white_fit, "residual_screen", lambda *_: {})
    monkeypatch.setattr(white_fit, "read_white", lambda *args: (tags.append(args[3]), (dict(result), args[3]))[1])
    out = white_fit.white_result(s, None, {"time_offset": 0.0})
    assert out["baseline"] == {"ramp": True, "source": "test", "r0": 1e-3, "r1": 50.0} | held
    assert tags == ["white_ramp"]
    off = white_fit.white_result(dict(s, ramp=False, ramp_source=""), None, {"time_offset": 0.0})
    assert off["baseline"] == {"ramp": False, "source": ""} | held
    assert tags == ["white_ramp", "white"]
    edge = white_fit.PRIOR_EDGE_FRAC * (reduce.RAMP_RATE_MAX - reduce.RAMP_RATE_MIN)
    for r1 in (reduce.RAMP_RATE_MIN + 0.5 * edge, reduce.RAMP_RATE_MAX - 0.5 * edge, float("nan")):
        est["r1"]["median"] = r1
        with pytest.raises(ValueError, match=r"ramp rate r1 .* sits at its prior bound"):
            white_fit.white_result(s, None, {"time_offset": 0.0})
    est["r1"]["median"], result["chain_over_tau"] = 50.0, 10.0  # the chain floor holds as before
    with pytest.raises(ValueError, match="autocorrelation times"):
        white_fit.white_result(s, None, {"time_offset": 0.0})


def test_an_orbit_from_another_ramp_setting_is_refused():
    """Stage 5 and the pass bar both refuse fits made under an earlier ramp rule."""
    held = {"noise_gp": True, "trace_terms": True, "start_trim_s": 1800}
    s = {"target": "T", "detector": "nrs1", "ramp": True} | held
    good = {"baseline": {"ramp": True, "source": "paper", "r0": 1e-3, "r1": 50.0} | held}
    reduce.check_baseline(s, good)
    bad = [
        ({}, "no ramp setting"),
        ({"baseline": {"ramp": False, "source": ""}}, "fitted with ramp = False"),
        ({"baseline": dict(good["baseline"], start_trim_s=144)}, "start_trim_s"),
        ({"baseline": dict(good["baseline"], noise_gp=False)}, "noise_gp"),
        ({"baseline": {k: v for k, v in good["baseline"].items() if k != "trace_terms"}}, "trace_terms"),
        ({"baseline": dict(good["baseline"], source=" ")}, "ramp with no source"),
        ({"baseline": dict(good["baseline"], r1=float("nan"))}, "ramp rate r1"),
        ({"baseline": dict(good["baseline"], r1=500.0)}, "ramp rate r1"),
    ]
    for o, message in bad:
        with pytest.raises((KeyError, ValueError), match=message):
            reduce.check_baseline(s, o)


def ar1(rng, nsteps: int, nwalkers: int, phi: float) -> np.ndarray:
    """Return an AR(1) chain of one parameter, step by step: integrated autocorrelation time (1 + phi) / (1 - phi)."""
    x = np.zeros((nsteps, nwalkers))
    for i in range(1, nsteps):
        x[i] = phi * x[i - 1] + rng.standard_normal(nwalkers)
    return x


def test_chain_over_tau_of_a_known_chain(tmp_path, monkeypatch):
    rng = np.random.default_rng(3)
    nsteps, nwalkers = 4000, 50
    slow, fast = ar1(rng, nsteps, nwalkers, 0.9), rng.standard_normal((nsteps, nwalkers))  # tau 19 and 1
    write_chain(tmp_path / "c.h5", np.stack([slow, fast], axis=2).reshape(-1, 2), ["rp", "c0"])
    c = reduce.chain_over_tau(str(tmp_path / "c.h5"), nwalkers, nsteps, ("rp",))
    assert (c.slowest_gated, c.slowest_ungated) == ("rp", "c0")
    assert c.chain_over_tau == pytest.approx(nsteps / 19.0, rel=0.15)
    assert c.ungated_chain_over_tau == pytest.approx(nsteps, rel=0.15)
    assert c.per_parameter == {"rp": c.chain_over_tau, "c0": c.ungated_chain_over_tau}
    with pytest.raises(ValueError, match="kept steps"):  # the file holds 50 walkers x 4000 steps
        reduce.chain_over_tau(str(tmp_path / "c.h5"), 40, nsteps, ("rp",))
    with pytest.raises(ValueError, match=r"no chain of the gated \['t0'\]"):  # a gated parameter must be there
        reduce.chain_over_tau(str(tmp_path / "c.h5"), nwalkers, nsteps, ("rp", "t0"))
    # a parameter that never moved has no autocorrelation time, and is refused though it is not gated
    write_chain(tmp_path / "stuck.h5", np.stack([fast, np.ones_like(fast)], axis=2).reshape(-1, 2), ["rp", "r0"])
    with pytest.raises(ValueError, match=r"\['r0 nan'\] are not finite and positive"):
        reduce.chain_over_tau(str(tmp_path / "stuck.h5"), nwalkers, nsteps, ("rp",))
    for tau in (np.inf, 0.0):  # each would give a ratio that is not a chain length (0 or infinity)
        monkeypatch.setattr(emcee.autocorr, "integrated_time", lambda *_a, t=tau, **_k: np.array([1.0, t]))
        with pytest.raises(ValueError, match="are not finite and positive"):
            reduce.chain_over_tau(str(tmp_path / "c.h5"), nwalkers, nsteps, ("rp",))


def test_the_chain_floor_gates_the_depth_and_orbit_only(tmp_path):
    """A slow ramp chain is reported and passes; a slow Rp/R*, t0, a/R* or inclination chain is refused."""
    rng = np.random.default_rng(7)
    # AR(1) with an autocorrelation time of 199 steps over 200 kept steps: emcee scores it about 11, under the floor
    slow = ar1(rng, KEPT, 50, 0.99)

    def write(path, slow_name: str, names: list) -> None:
        flat = np.stack([slow if n == slow_name else rng.standard_normal((KEPT, 50)) for n in names], axis=2)
        write_chain(path, flat.reshape(-1, len(names)), names)

    # white light, read and checked as white_fit.py does: the free orbit and Rp/R* are gated, the ramp is not
    s = dict(settings([]), nsteps=KEPT + 100, nburn=100, rp_check_frac=0.3)
    fit = {"time_offset": 0.0, "t0_lo": 0.2, "t0_hi": 0.8, "a_lo": 6.6, "a_hi": 15.4, "inc_lo": 75.0, "inc_hi": 90.0}
    run = tmp_path / "nrs1" / "Stage5_white" / "S5_x" / "ap4_bg8"
    run.mkdir(parents=True)
    medians = {
        "rp": 0.1,
        "t0": 0.5,
        "a": 11.0,
        "inc": 87.0,
        "c0": 1.0,
        "c1": 0.0,
        "scatter_mult": 1.1,
        "r0": 1e-3,
        "r1": 50.0,
    }
    pd.DataFrame(
        {
            "Parameter": list(medians),
            "16th": list(medians.values()),
            "50th": list(medians.values()),
            "84th": list(medians.values()),
        }
    ).to_csv(run / "S5_emcee_fitparams_white.csv", index=False)
    white = list(medians)

    def read_and_check(slow_name: str, names: list, fixed: bool = False) -> dict:
        write(run / "S5_emcee_samples_white.h5", slow_name, names)
        out, _ = white_fit.read_white(
            dict(s, fixed_orbit=fixed), tmp_path, dict(fit, a_value=11.0, t0_rel=0.5, inc_value=87.0), "white"
        )
        white_fit.check_white(dict(s, fixed_orbit=fixed), fit, out)
        return out

    out = read_and_check("r0", white)
    assert out["chain_over_tau"] >= reduce.MIN_CHAIN_OVER_TAU > out["ungated_chain_over_tau"]
    assert out["slowest_ungated"] == "r0"
    assert set(out["per_parameter"]) == set(white)
    for name in ("rp", "t0", "a", "inc"):  # literal names: a gate on Rp/R* alone fails here
        with pytest.raises(ValueError, match=f"autocorrelation times of {name} long"):
            read_and_check(name, white)
    with pytest.raises(ValueError, match=r"no chain of the gated \['t0'\]"):
        read_and_check("r0", [n for n in white if n != "t0"])
    # a fixed-orbit fit has no t0, a or inc chain: Rp/R* alone is gated
    out = read_and_check("r0", ["rp", "c0", "c1", "scatter_mult", "r0", "r1"], fixed=True)
    assert (out["slowest_gated"], out["slowest_ungated"]) == ("rp", "r0")

    # channels: the ramp of channel 3 is slow and recorded in the report; a slow Rp/R* stops the bar
    n = 6
    lo = 3.0 + 0.02 * np.arange(n)
    err = np.full(n, 2e-4)
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(n, 0.1) + 1e-5 * rng.standard_normal(n), err, lo, lo + 0.02, rng)
    ch3 = next((tmp_path / "nrs1" / "Stage5_pub").rglob("S5_emcee_samples_ch03.h5"))
    write(ch3, "r0", ["rp", "c0", "c1", "r0", "r1"])
    g = compare.chain_report(compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT))
    assert g["slowest_ungated"] == "r0 (channel 3)"
    every = {r["ch"]: r for r in g["chain_over_tau_per_channel"]}
    assert sorted(every) == list(range(n))
    assert set(every[3]) == {"ch", "rp", "c0", "c1", "r0", "r1"}
    assert g["shortest_ungated_chain_over_tau"] == every[3]["r0"] < reduce.MIN_CHAIN_OVER_TAU
    assert g["shortest_chain_over_tau"] >= reduce.MIN_CHAIN_OVER_TAU
    # the science grid, not compared with a paper, reports its chains too
    fake_stage5(tmp_path, "sci", np.full(n, 0.1), err, lo, lo + 0.02, rng)
    write(next((tmp_path / "nrs1" / "Stage5_sci").rglob("S5_emcee_samples_ch02.h5")), "r1", ["rp", "c0", "r0", "r1"])
    report = compare.chain_report(compare.fitted_rp(tmp_path, "nrs1", "sci", 50, KEPT))
    assert report["slowest_ungated"] == "r1 (channel 2)"
    assert len(report["chain_over_tau_per_channel"]) == n
    write(ch3, "rp", ["rp", "c0", "c1", "r0", "r1"])
    with pytest.raises(ValueError, match=r"channels \[3\] are under 20 autocorrelation times of \['rp'\]"):
        compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)
