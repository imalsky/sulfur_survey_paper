"""Tests of the reduction driver's own arithmetic: the tilt screen, the control files, the chain check, the bar."""
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import emcee
import eureka
import h5py
import numpy as np
import pandas as pd
import pytest
import xarray as xr
import yaml
from astropy.io import fits
from astropy.table import Table
from eureka.lib.readECF import MetaClass
from eureka.lib.readEPF import Parameters
from eureka.lib.util import manual_clip
from eureka.S2_calibrations.s2_meta import S2MetaClass
from eureka.S4_generate_lightcurves import generate_LD
from eureka.S5_lightcurve_fitting.models import StepModel
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_grids import StellarGrids

import compare
import ld_repairs
import prefetch_ld
import reduce
import soss_stage123
import white_fit

N_INT = 465
EVENT = 270
N_REMOVED = 3
REVISION = reduce.revision_of("WASP-15b")  # a G395H visit
LISTED = [{"first_integration": EVENT, "n_removed": N_REMOVED, "source": "test"}]


def stage3(topdir, det: str, width: np.ndarray) -> None:
    run = topdir / det / "Stage3" / "S3_test_run1"
    (run / "ap4_bg8").mkdir(parents=True)
    with h5py.File(run / "ap4_bg8" / "S3_test_SpecData.h5", "w") as f:
        f["centroid_sy"] = width
    (run / reduce.STAGE3_COMPLETE).write_text(json.dumps({"stage3_revision": REVISION,
                                                          "masked_columns": []}) + "\n")


def stage4(topdir, det: str, variant: str, time: np.ndarray, flux: np.ndarray) -> None:
    run = topdir / det / f"Stage4_{variant}" / "S4_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    with h5py.File(run / "S4_test_LCData.h5", "w") as f:
        f["time"], f["flux_white"] = time, flux
        f["err"], f["err_white"] = np.full((2, time.size), 1e-3), np.full(time.size, 1e-3)
        f["mask"], f["mask_white"] = np.zeros((2, time.size), np.int8), np.zeros(time.size, np.int8)


def settings(events: list) -> dict:
    return {"detector": "nrs1", "label": "test_nrs1", "target": "Test-1b", "tilt_events": events, "period": 4.0,
            "nwalkers": 50, "nsteps": 3000, "nburn": 1000,
            "t0_bjd": 2460000.6, "t14_h": 2.4, "a_rs": 11.0, "inc": 87.0, "rp_rs": 0.1, "a_lo_frac": 0.6,
            "a_hi_frac": 1.4, "inc_lo": 75.0, "inc_hi": 90.0, "template_set": "nirspec", "stage3_revision": REVISION,
            "start_trim_s": 0, "spot_windows": [], "removed_integrations": [], "fixed_orbit": False, "ramp": False,
            "ramp_source": ""}


def test_step_sigma_scores_a_jump_and_not_a_trend():
    rng = np.random.default_rng(1)
    noise = rng.standard_normal(N_INT)
    # 0.5 sigma_pt per integration: a plain difference of two block medians would score it 13
    trend = 0.5 * np.arange(N_INT)
    sigma = white_fit.step_sigma(trend + noise)
    assert np.isnan(sigma[:2 * white_fit.SCREEN_WINDOW]).all()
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
            tmp_path / name / "S5_test_ap4_bg8_Table_Save_white.txt", format="ascii.ecsv")
    clean = white_fit.residual_screen(str(tmp_path / "clean"), "nrs1", 0.0, [])
    assert clean["largest_sigma"] < 6.0 and time[0] <= clean["t_bmjd"] <= time[-1] and not clean["cleared"]
    with pytest.raises(ValueError, match="white-light residuals step"):
        white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1", 0.0, [])
    at = float(time[EVENT])
    for cleared in ([{"bmjd": at + 0.1, "max_sigma": 1e3, "source": "x"}],  # listed elsewhere in time
                    [{"bmjd": at, "max_sigma": 7.5, "source": "x"}]):  # larger than listed
        with pytest.raises(ValueError, match="white-light residuals step"):
            white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1", 0.0, cleared)
    kept = white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1", 0.0,
                                     [{"bmjd": at, "max_sigma": 1e3, "source": "x"}])
    assert kept["cleared"] and kept["largest_sigma"] > white_fit.RESIDUAL_SIGMA
    assert kept["largest_unlisted_sigma"] < white_fit.RESIDUAL_SIGMA
    # A cleared step must not hide a second, smaller step that is not listed.
    (tmp_path / "two").mkdir()
    second = EVENT // 2
    i = np.arange(N_INT)
    Table({"time": time, "lcdata": flux - 0.0026 * (i >= EVENT) - 0.0015 * (i >= second), "model": np.ones(N_INT)}).write(
        tmp_path / "two" / "S5_test_ap4_bg8_Table_Save_white.txt", format="ascii.ecsv")
    with pytest.raises(ValueError, match="white-light residuals step"):
        white_fit.residual_screen(str(tmp_path / "two"), "nrs1", 0.0, [{"bmjd": at, "max_sigma": 1e3, "source": "x"}])


def test_control_files_of_the_white_and_channel_fits(tmp_path):
    time = 60000.0 + np.arange(N_INT) * 0.00074
    step = -0.003
    stage4(tmp_path, "nrs1", "sci", time, 1e6 * (1.0 + step * (np.arange(N_INT) >= EVENT)))
    s = settings(LISTED)
    assert reduce.load_settings("WASP-39b", "nrs1")["tilt_events"][0].keys() == LISTED[0].keys()
    fit, sizes = white_fit.white_start(s, tmp_path)
    assert sizes == pytest.approx([step], rel=1e-6)
    assert fit["t0_lo"] < fit["t0_rel"] < fit["t0_hi"]
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0, 1], dict(fit, ramp=None), sizes)
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert ptypes(epf) == {"t0": "'white_fixed'", "inc": "'white_fixed'", "a": "'white_fixed'", "rp": "'free'"}
    assert "$" not in epf and "$" not in ecf
    assert eureka_fits_white(ecf_dir)
    # Eureka!'s StepModel applies the step where time - time[0] >= steptime: that must start at the event.
    steptime = float(next(line.split()[1] for line in epf.splitlines() if line.startswith("steptime0")))
    assert int(np.argmax(time - time[0] >= steptime)) == EVENT
    assert f"manual_clip     [[{EVENT}, {EVENT + N_REMOVED}]]" in ecf and "skip_channels [0, 1]" in ecf
    assert "run_nsteps          3000" in ecf and "[batman_tr,polynomial,step]" in ecf

    orbit = {"detectors": {"nrs1": {"time_offset": 60000.0, "t0_bmjd": 60000.17, "a_rs": 11.4, "inc": 87.8,
                                    "rp": 0.146, "steps": [step], "baseline": {"ramp": False, "source": ""}}}}
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "sci/chunk00", [1], reduce.channel_fit(s, orbit), [step])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert ptypes(epf) == {"t0": "'fixed'", "inc": "'fixed'", "a": "'fixed'", "rp": "'free'"}
    assert not eureka_fits_white(ecf_dir)  # a channel fit must not take a white-light prior
    assert f"steptime0    {steptime:.8f}   'fixed'" in epf and "step0        -3.000000e-03   'free'" in epf
    assert "a            11.4" in epf and "inc          87.8" in epf and "run_nburn           1000" in ecf
    assert f"manual_clip     [[{EVENT}, {EVENT + N_REMOVED}]]" in ecf and "nrs1/Stage5_sci/chunk00/" in ecf

    ecf_dir = reduce.render_s5(dict(s, tilt_events=[]), tmp_path, "sci", "sci/chunk01", [1],
                               reduce.channel_fit(s, orbit), [])
    assert "step0" not in (ecf_dir / "S5_fit_par.epf").read_text()
    assert "manual_clip     None" in (ecf_dir / "S5_test_nrs1.ecf").read_text()

    # a listed ramp: in the channels r1 is free inside 5-100/day from its white-light median, as r0 is; a start
    # trim of 10 integrations' worth of time, a paper's removed integrations and one spot window are all removed
    ramped = dict(s, ramp=True, ramp_source="test")
    orbit["detectors"]["nrs1"]["baseline"] = {"ramp": True, "source": "test", "r0": 1e-3, "r1": 42.0}
    window = {"start_bmjd": time[100], "end_bmjd": time[119], "source": "test"}
    removed = [{"first_integration": 200, "n_removed": 15, "source": "test"}]
    plain = dict(ramped, tilt_events=[], start_trim_s=10 * 0.00074 * reduce.SECONDS_PER_DAY, spot_windows=[window],
                 removed_integrations=removed)
    ecf_dir = reduce.render_s5(plain, tmp_path, "sci", "sci/chunk02", [1], reduce.channel_fit(ramped, orbit), [])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert "r1           4.200000e+01   'free'   5.0   100.0   U" in epf
    assert "r0           0.0001   'free'   -0.05   0.05   U" in epf
    # the removed integrations add no step to the model
    assert "[batman_tr,polynomial,expramp]" in ecf and "manual_clip     [[0, 10], [200, 215], [100, 120]]" in ecf
    with pytest.raises(ValueError, match=r"targets\.toml now says False"):  # orbit.json of another ramp setting
        reduce.channel_fit(s, orbit)
    del orbit["detectors"]["nrs1"]["baseline"]["source"]
    with pytest.raises(KeyError, match="before the ramp was listed per visit"):
        reduce.channel_fit(ramped, orbit)


@pytest.mark.parametrize(("trim_integrations", "removed", "first_kept"),
                         [(0, [], 0), (10, [], 10),
                          (10, [{"first_integration": 10, "n_removed": 10, "source": "t"}], 20)])
def test_a_tilt_step_falls_on_its_integration_after_the_start_trim(tmp_path, trim_integrations, removed, first_kept):
    """Through Eureka!'s own clip and step model, the step starts at the first kept integration after the event.

    Eureka! removes the clipped integrations and counts the step time from the first one kept, which a removed
    range that meets the start trim moves on.
    """
    time = 60000.0 + np.arange(N_INT) * 0.00074
    stage4(tmp_path, "nrs1", "sci", time, np.ones(N_INT))
    s = dict(settings(LISTED), start_trim_s=(trim_integrations - 0.5) * 0.00074 * reduce.SECONDS_PER_DAY,
             removed_integrations=removed)
    fit = {"orbit_ptype": "'fixed'", "time_offset": 60000.0, "t0_rel": 0.17, "t0_lo": 0, "t0_hi": 10, "inc_value": 87.0,
           "inc_lo": 0, "inc_hi": 90, "a_value": 11.0, "a_lo": 1, "a_hi": 100, "rp_start": 0.1,
           "rp_ptype": "'free'", "ramp": None}
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [-0.003])
    meta = MetaClass(str(ecf_dir), "S5_test_nrs1.ecf")
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    _, lc, _ = manual_clip(xr.Dataset({"data": ("time", np.ones(N_INT))}, coords={"time": time}), meta, log)
    model = StepModel(parameters=Parameters(str(ecf_dir), "S5_fit_par.epf"), time=lc.time.values).eval()
    kept = np.flatnonzero(np.isin(time, lc.time.values))
    assert kept[0] == first_kept
    assert kept[int(np.argmax(model != 1.0))] == EVENT + N_REMOVED  # the first kept integration after the event
    with pytest.raises(ValueError, match="before the first kept integration"):
        reduce.render_s5(dict(s, start_trim_s=(EVENT + 0.5) * 0.00074 * reduce.SECONDS_PER_DAY), tmp_path, "sci",
                         "white", [0], fit, [-0.003])
    past_end = [{"first_integration": N_INT - 5, "n_removed": 10, "source": "t"}]
    with pytest.raises(ValueError, match="run past the light curve"):
        reduce.render_s5(dict(s, removed_integrations=past_end), tmp_path, "sci", "white", [0], fit, [-0.003])


def test_an_integration_with_a_near_zero_error_is_removed(tmp_path):
    """One integration whose error collapses in a channel (a whole-frame jump leaving one group) is removed from
    the fit of every grid; more than MAX_LOW_ERROR_INTEGRATIONS of them is refused."""
    time = 60000.0 + np.arange(N_INT) * 0.00074
    stage4(tmp_path, "nrs1", "sci", time, np.ones(N_INT))
    stage4(tmp_path, "nrs1", "pub", time, np.ones(N_INT))
    pub = next((tmp_path / "nrs1" / "Stage4_pub").rglob("S4_test_LCData.h5"))
    with h5py.File(pub, "r+") as f:
        err, mask = f["err"][:], f["mask"][:]
        err[1, 7] = 1e-7
        err[0, 20:24], mask[0, 20:24] = 0.0, 1  # points Eureka! masked: not broken fits, not removed
        f["err"][...], f["mask"][...] = err, mask
    fit = {"orbit_ptype": "'fixed'", "time_offset": 60000.0, "t0_rel": 0.17, "t0_lo": 0, "t0_hi": 10, "inc_value": 87.0,
           "inc_lo": 0, "inc_hi": 90, "a_value": 11.0, "a_lo": 1, "a_hi": 100, "rp_start": 0.1,
           "rp_ptype": "'free'", "ramp": None}
    s = dict(settings([]), removed_integrations=[])
    ecf = (reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, []) / "S5_test_nrs1.ecf").read_text()
    assert "manual_clip     [[7, 8]]" in ecf
    with h5py.File(pub, "r+") as f:
        err[1, 10:14] = 1e-7
        f["err"][...] = err
    with pytest.raises(ValueError, match="look at their ramps"):
        reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [])


def test_a_ramp_without_a_source_is_refused(monkeypatch):
    table = reduce.load_targets()
    table["WASP-39b_MIRI_LRS"]["ramp_source"] = " "
    monkeypatch.setattr(reduce, "load_targets", lambda: table)
    with pytest.raises(ValueError, match="ramp = true needs a ramp_source"):
        reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")


def test_a_white_light_ramp_rate_at_its_bound_is_refused(monkeypatch):
    """r1 is checked as a/R* is, on a fixed-orbit visit too (HD 209458b MIRI has a ramp and a fixed orbit)."""
    s = {"target": "T", "detector": "mirimage", "rp_rs": 0.1, "rp_check_frac": 0.1, "fixed_orbit": True,
         "ramp": True, "ramp_source": "test", "screen_cleared": []}
    est = {"r0": {"median": 1e-3}, "r1": {"median": 50.0}}
    result = {"rp": 0.1, "chain_over_tau": 40.0, "slowest_gated": "rp", "estimates": est}
    tags = []
    monkeypatch.setattr(white_fit, "residual_screen", lambda *_: {})
    monkeypatch.setattr(white_fit, "read_white", lambda *args: (tags.append(args[3]), (dict(result), args[3]))[1])
    out = white_fit.white_result(s, None, {"time_offset": 0.0})
    assert out["baseline"] == {"ramp": True, "source": "test", "r0": 1e-3, "r1": 50.0}
    assert tags == ["white_ramp"]
    off = white_fit.white_result(dict(s, ramp=False, ramp_source=""), None, {"time_offset": 0.0})
    assert off["baseline"] == {"ramp": False, "source": ""}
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
    s = {"target": "T", "detector": "nrs1", "ramp": True}
    good = {"baseline": {"ramp": True, "source": "paper", "r0": 1e-3, "r1": 50.0}}
    reduce.check_baseline(s, good)
    bad = [({}, "no ramp setting"), ({"baseline": {"ramp": False, "source": ""}}, "fitted with ramp = False"),
           ({"baseline": dict(good["baseline"], source=" ")}, "ramp with no source"),
           ({"baseline": dict(good["baseline"], r1=float("nan"))}, "ramp rate r1"),
           ({"baseline": dict(good["baseline"], r1=500.0)}, "ramp rate r1")]
    for o, message in bad:
        with pytest.raises((KeyError, ValueError), match=message):
            reduce.check_baseline(s, o)


def test_every_target_and_default_mode_is_known_to_the_manifest():
    import manifest
    table = reduce.load_targets()
    modes = {t["mode"] for name, t in table.items() if name not in ("defaults", "excluded")}
    modes |= {k for k, v in table["defaults"].items() if isinstance(v, dict)}
    assert modes <= set(manifest.MODES), sorted(modes - set(manifest.MODES))


def test_the_manifest_window_is_the_visit_of_the_named_mode():
    import manifest
    rows = [{"obs_id": "jw01234-o001_t1_nirspec_g395h", "filters": "F290LP;G395H", "t_min": "1.0", "t_max": "1.1"},
            {"obs_id": "jw01234-o001_t1_nirspec_prism", "filters": "CLEAR;PRISM", "t_min": "1.3", "t_max": "1.4"}]
    assert manifest.visit_window(rows, "1234", 1, "G395H")[:2] == (1.0, 1.1)
    with pytest.raises(ValueError, match="not in that mode"):
        manifest.visit_window(rows, "1234", 1, "F322W2")

def eureka_fits_white(ecf_dir) -> bool:
    """Whether Eureka! 1.4 runs the white-light fit on these control files: s5_fit.py's own test (meta.whitep)."""
    params = Parameters(str(ecf_dir), "S5_fit_par.epf")
    return any("white_free" in v or "white_fixed" in v for v in params.dict.values())


def ptypes(epf: str) -> dict:
    rows = [line.split() for line in epf.splitlines() if line and not line.startswith("#")]
    return {r[0]: r[2] for r in rows if r[0] in ("t0", "inc", "a", "rp")}


def write_chain(path, flat: np.ndarray, names: list) -> None:
    with h5py.File(path, "w") as f:
        f["sample"] = np.arange(flat.shape[0])
        for k, name in enumerate(names):
            f[name] = flat[:, k]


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
    medians = {"rp": 0.1, "t0": 0.5, "a": 11.0, "inc": 87.0, "c0": 1.0, "c1": 0.0, "scatter_mult": 1.1, "r0": 1e-3,
               "r1": 50.0}
    pd.DataFrame({"Parameter": list(medians), "16th": list(medians.values()), "50th": list(medians.values()),
                  "84th": list(medians.values())}).to_csv(run / "S5_emcee_fitparams_white.csv", index=False)
    white = list(medians)

    def read_and_check(slow_name: str, names: list, fixed: bool = False) -> dict:
        write(run / "S5_emcee_samples_white.h5", slow_name, names)
        out, _ = white_fit.read_white(dict(s, fixed_orbit=fixed), tmp_path, dict(fit, a_value=11.0, t0_rel=0.5,
                                                                                inc_value=87.0), "white")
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

    # channels: the ramp of channel 3 is slow and recorded in the bar; a slow Rp/R* stops the bar
    n = 6
    lo = 3.0 + 0.02 * np.arange(n)
    err = np.full(n, 2e-4)
    pd.DataFrame({"wave_low": lo, "wave_hig": lo + 0.02, "rp/rs": np.full(n, 0.1), "rp/rs_err_low": err,
                  "rp/rs_err_hih": err}).to_csv(tmp_path / "pub.csv")
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(n, 0.1) + 1e-5 * rng.standard_normal(n), err, lo, lo + 0.02, rng)
    ch3 = next((tmp_path / "nrs1" / "Stage5_pub").rglob("S5_emcee_samples_ch03.h5"))
    write(ch3, "r0", ["rp", "c0", "c1", "r0", "r1"])
    g = compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])
    assert g["slowest_ungated"] == "r0 (channel 3)"
    every = {r["ch"]: r for r in g["chain_over_tau_per_channel"]}
    assert sorted(every) == list(range(n))
    assert set(every[3]) == {"ch", "rp", "c0", "c1", "r0", "r1"}
    assert g["shortest_ungated_chain_over_tau"] == every[3]["r0"] < reduce.MIN_CHAIN_OVER_TAU
    assert g["shortest_chain_over_tau"] >= reduce.MIN_CHAIN_OVER_TAU
    # the science grid, not compared with a paper, reports its chains too
    fake_stage5(tmp_path, "sci", np.full(n, 0.1), err, lo, lo + 0.02, rng)
    write(next((tmp_path / "nrs1" / "Stage5_sci").rglob("S5_emcee_samples_ch02.h5")), "r1", ["rp", "c0", "r0", "r1"])
    report = compare.write_science("T", tmp_path, "nrs1", "G395H", 50, KEPT)[1]
    assert report["slowest_ungated"] == "r1 (channel 2)"
    assert len(report["chain_over_tau_per_channel"]) == n
    write(ch3, "rp", ["rp", "c0", "c1", "r0", "r1"])
    with pytest.raises(ValueError, match=r"channels \[3\] are under 20 autocorrelation times of \['rp'\]"):
        compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])


def test_constant_r_bins():
    lo, hi = reduce.bin_edges("R100:2.88:5.17")
    assert np.allclose(0.5 * (lo + hi) / (hi - lo), 100.0)
    assert lo[0] == 2.88 and hi[-1] <= 5.17 < hi[-1] * reduce.CONSTANT_R_RATIO
    assert np.allclose(lo[1:], hi[:-1])


KEPT = 200  # kept steps per walker of the fake channel chains


def fake_stage5(topdir, variant: str, rp: np.ndarray, err: np.ndarray, lo: np.ndarray, hi: np.ndarray, rng) -> None:
    np.savetxt(topdir / "nrs1" / f"bins_{variant}.txt", np.column_stack([lo, hi]), fmt="%.6f")
    run = topdir / "nrs1" / f"Stage5_{variant}" / "chunk00" / "S5_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    for ch in range(rp.size):
        pd.DataFrame({"Parameter": ["rp", "scatter_mult"], "16th": [rp[ch] - err[ch], 0.9],
                      "50th": [rp[ch], 1.0], "84th": [rp[ch] + err[ch], 1.1]}
                     ).to_csv(run / f"S5_emcee_fitparams_ch{ch:02d}.csv", index=False)
        write_chain(run / f"S5_emcee_samples_ch{ch:02d}.h5", rng.standard_normal((KEPT * 50, 2)), ["rp", "c0"])


@pytest.mark.parametrize(("offset_ppm", "scatter_sigma", "error_scale", "passes"),
                         [(300.0, 0.3, 1.0, True), (300.0, 0.3, 1.5, False), (0.0, 2.0, 1.0, False)])
def test_pass_bar(tmp_path, offset_ppm, scatter_sigma, error_scale, passes):
    """One constant offset is free; scatter beyond the errors or errors 1.5 times the published ones fail."""
    rng = np.random.default_rng(4)
    n = 60
    lo = 3.0 + 0.02 * np.arange(n)
    hi = lo + 0.02
    rp_pub, err_pub = np.full(n, 0.1), np.full(n, 2e-4)
    pub = pd.DataFrame({"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err_pub,
                        "rp/rs_err_hih": err_pub})
    pub.to_csv(tmp_path / "pub.csv")
    depth = rp_pub**2 + offset_ppm / compare.PPM + scatter_sigma * 2 * rp_pub * err_pub * rng.standard_normal(n)
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.sqrt(depth), error_scale * err_pub, lo, hi, rng)
    g = compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])
    assert g["pass"] is passes
    assert g["offset_ppm"] == pytest.approx(offset_ppm, abs=10.0)
    assert g["median_error_ratio_ours_over_published"] == pytest.approx(error_scale, rel=0.03)  # our Rp/R* holds the offset


def alternate(n: int, size: float) -> np.ndarray:
    """+size, -size, ... : a pattern with no offset and no slope."""
    return size * np.where(np.arange(n) % 2 == 0, 1.0, -1.0)


def bar_on_pattern(tmp_path, resid_sigma, err_low=2e-4, err_high=2e-4, ours_err=2e-4) -> dict:
    """Bar of fits that differ from a flat published spectrum by resid_sigma, in the bar's error of a bin."""
    n = resid_sigma.size
    lo = 3.0 + 0.02 * np.arange(n)
    pd.DataFrame({"wave_low": lo, "wave_hig": lo + 0.02, "rp/rs": np.full(n, 0.1), "rp/rs_err_low": np.full(n, err_low),
                  "rp/rs_err_hih": np.full(n, err_high)}).to_csv(tmp_path / "pub.csv")
    sigma = 2 * 0.1 * np.hypot(ours_err, 0.5 * (err_low + err_high))  # depth errors, in quadrature
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.sqrt(0.01 + resid_sigma * sigma), np.full(n, ours_err), lo, lo + 0.02,
                np.random.default_rng(4))
    return compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])


@pytest.mark.parametrize(("case", "failing"), [
    ("median", "median_abs_resid_below_0.5"), ("outliers", "fraction_beyond_2sigma_below_0.05"),
    ("small_errors", "error_ratio_in_0.7_1.4"), ("asymmetric_published", None)])
def test_each_pass_bar_check_alone(tmp_path, case, failing):
    """Each check fails on its own when only its statistic is off; published errors are the mean of both sides."""
    n = 60
    if case == "median":
        g = bar_on_pattern(tmp_path, alternate(n, 0.75))
    elif case == "outliers":
        r = alternate(n, 0.1)
        r[5::10] = alternate(6, 3.0)  # 6 of 60 bins beyond 2 errors
        g = bar_on_pattern(tmp_path, r)
    elif case == "small_errors":
        g = bar_on_pattern(tmp_path, alternate(n, 0.2), ours_err=1.2e-4)
    else:  # ours 2e-4 against published 1e-4 and 3e-4: the ratio is 1, not 2 as against the lower error alone
        g = bar_on_pattern(tmp_path, alternate(n, 0.2), err_low=1e-4, err_high=3e-4)
        assert g["median_error_ratio_ours_over_published"] == pytest.approx(1.0, rel=0.03)
    assert {name for name, ok in g["checks"].items() if not ok} == ({failing} if failing else set())


def slope_case(tmp_path, n: int, slope_ppm_per_um: float, scatter_sigma: float, err_pub_value: float = 2e-4):
    """Write a published spectrum and fits that differ from it by a line plus scatter; return the bar's inputs."""
    rng = np.random.default_rng(4)
    lo = 3.0 + 0.02 * np.arange(n)
    hi = lo + 0.02
    rp_pub, err_pub = np.full(n, 0.1), np.full(n, err_pub_value)
    pd.DataFrame({"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err_pub,
                  "rp/rs_err_hih": err_pub}).to_csv(tmp_path / "pub.csv")
    wave = 0.5 * (lo + hi)
    depth = (rp_pub**2 + slope_ppm_per_um / compare.PPM * (wave - wave.mean())
             + scatter_sigma * 2 * rp_pub * 2e-4 * rng.standard_normal(n))
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.sqrt(depth), np.full(n, 2e-4), lo, hi, rng)
    return wave, depth - rp_pub**2


@pytest.mark.parametrize(("slope_ppm_per_um", "passes"), [(0.0, True), (30.0, False), (-30.0, False)])
def test_pass_bar_slope(tmp_path, slope_ppm_per_um, passes):
    """A slope of the difference of either sign fails the bar when the other three checks see nothing."""
    wave, diff = slope_case(tmp_path, 60, slope_ppm_per_um, 0.3)
    g = compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])
    assert g["pass"] is passes
    assert g["checks"]["slope_within_3_scaled_errors"] is passes
    assert all(ok for name, ok in g["checks"].items() if name != "slope_within_3_scaled_errors")
    # numpy's own scaled covariance with equal weights; the bar's weights differ by under 1e-3 (our depth error
    # follows Rp/R*), and one degree of freedom fewer would change the error by 9e-3
    coef, cov = np.polyfit(wave, diff, 1, cov=True)
    assert g["slope_ppm_per_um"] == pytest.approx(coef[0] * compare.PPM, abs=0.02)
    assert g["slope_err_scaled_ppm_per_um"] == pytest.approx(np.sqrt(cov[0, 0]) * compare.PPM, rel=2e-3)
    assert g["slope_err_scaled_ppm_per_um"] < 0.5 * g["slope_err_ppm_per_um"]


@pytest.mark.parametrize(("n", "scatter_sigma", "err_pub", "message"),
                         [(3, 0.3, 2e-4, "slope check needs"), (60, 0.0, 2e-4, "exact straight line"),
                          (60, 0.3, 0.0, "not finite and positive"), (60, 0.3, np.inf, "not finite and positive")])
def test_pass_bar_refuses_what_it_cannot_judge(tmp_path, n, scatter_sigma, err_pub, message):
    """Too few bins, a difference with no scatter and an error that is zero or infinite are refused."""
    slope_case(tmp_path, n, 0.0, scatter_sigma, err_pub)
    with pytest.raises(ValueError, match=message):
        compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])


def test_compare_refuses_a_short_chain_and_stale_files(tmp_path):
    rng = np.random.default_rng(6)
    lo = np.array([3.0, 3.02])
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(2, 0.1), np.full(2, 2e-4), lo, lo + 0.02, rng)
    files = sorted((tmp_path / "nrs1" / "Stage5_pub").rglob("S5_emcee_samples_ch01.h5"))
    # AR(1) with an autocorrelation time of 199 steps: the chain is one of them long, and emcee's estimate is 11
    slow = np.zeros((KEPT, 50, 1))
    for i in range(1, KEPT):
        slow[i] = 0.99 * slow[i - 1] + rng.standard_normal((50, 1))
    write_chain(files[0], slow.reshape(-1, 1), ["rp"])
    with pytest.raises(ValueError, match=r"channels \[1\] are under"):
        compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)
    newer = (tmp_path / "orbit.json").stat().st_mtime + 100.0
    os.utime(tmp_path / "orbit.json", (newer, newer))
    with pytest.raises(ValueError, match="older than orbit.json"):
        compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)


def test_compare_refuses_a_channel_ramp_rate_at_its_bound(tmp_path):
    rng = np.random.default_rng(7)
    lo = np.array([3.0, 3.02])
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(2, 0.1), np.full(2, 2e-4), lo, lo + 0.02, rng)
    for ch, r1 in enumerate((40.0, reduce.RAMP_RATE_MAX - 0.5)):
        f = next((tmp_path / "nrs1" / "Stage5_pub").rglob(f"S5_emcee_fitparams_ch{ch:02d}.csv"))
        t = pd.read_csv(f)
        pd.concat([t, pd.DataFrame({"Parameter": ["r1"], "16th": [r1 - 1], "50th": [r1], "84th": [r1 + 0.4]})]
                  ).to_csv(f, index=False)
    with pytest.raises(ValueError, match=r"channel 1: ramp rate r1 99\.50 per day sits at its prior bound"):
        compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)


@pytest.mark.parametrize(("case", "message"), [
    ("channel_missing", r"fitted channels \[0, 1, 3, 4, 5\] do not match 6 bins"),
    ("published_bin_missing", r"our bin 3\.04-3\.06 um matches 0 published bins"),
    ("published_bin_twice", r"our bin 3\.04-3\.06 um matches 2 published bins")])
def test_compare_refuses_fits_that_do_not_match_the_bins(tmp_path, case, message):
    """A bin without its channel fit, or a bin that is not exactly one published bin, stops the bar."""
    n = 6
    lo = np.round(3.0 + 0.02 * np.arange(n), 6)
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(n, 0.1), np.full(n, 2e-4), lo, lo + 0.02, np.random.default_rng(8))
    pub = pd.DataFrame({"wave_low": lo, "wave_hig": lo + 0.02, "rp/rs": np.full(n, 0.1),
                        "rp/rs_err_low": np.full(n, 2e-4), "rp/rs_err_hih": np.full(n, 2e-4)})
    if case == "channel_missing":
        next((tmp_path / "nrs1" / "Stage5_pub").rglob("S5_emcee_fitparams_ch02.csv")).unlink()
    elif case == "published_bin_missing":
        pub = pub.drop(index=2)
    else:
        pub = pd.concat([pub, pub.iloc[[2]]])
    pub.to_csv(tmp_path / "pub.csv")
    with pytest.raises(ValueError, match=message):
        compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])


def test_a_detector_not_compared_is_written_and_listed_but_not_judged(tmp_path, monkeypatch):
    """TOI-1130b SOSS order 2: its spectrum is written, with no published grid or pass bar, and listed."""
    reason = "one published bin in the fit band"
    settings_of = {det: {"target": "T", "detector": det, "ramp": False, "mode": "SOSS", "nwalkers": 50,
                         "nsteps": 3000, "nburn": 1000, "pub_file": str(tmp_path / det),
                         "pub_label": "test", "fit_band_um": [], "not_compared": reason if det == "order2" else ""}
                   for det in ("order1", "order2")}
    wave = np.linspace(1.0, 2.0, 10)
    judged, compared = [], []

    def group_bar(_topdir, det, *_a):
        judged.append(det)
        printed = ("n_bins", "offset_ppm", "median_abs_resid_sigma", "fraction_beyond_2sigma",
                   "median_error_ratio_ours_over_published", "slope_ppm_per_um", "slope_err_scaled_ppm_per_um",
                   "slope_over_scaled_err", "shortest_chain_over_tau", "slowest_ungated",
                   "shortest_ungated_chain_over_tau")
        return dict.fromkeys(printed, 0.0) | {"pass": True, "checks": {}, "_plot": (wave,) * 6,
                                              "published_bins_not_compared_um": []}

    fitted = dict.fromkeys(("t0_bjd_tdb", "a_rs", "inc", "rp", "scatter_mult", "steps"), 0.0)
    orbit = {det: fitted | {"baseline": {"ramp": False, "source": ""}} for det in settings_of}
    sampler = {det: {"nwalkers": 50, "nsteps": 3000, "nburn": 1000, "seed": 1234} for det in settings_of}
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": orbit, "sampler": sampler}))
    monkeypatch.setattr(compare, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(compare, "detectors", lambda _t: sorted(settings_of))
    monkeypatch.setattr(compare, "revision_of", lambda _t: REVISION)
    monkeypatch.setattr(compare, "stage3_revision",
                        lambda _topdir, _dets, cmp, revision: compared.extend(cmp) or revision)
    monkeypatch.setattr(compare, "load_settings", lambda _t, det: settings_of[det])
    monkeypatch.setattr(compare, "write_science", lambda _t, _topdir, det, mode, *_a: (f"{mode}_{det}.csv", {}))
    monkeypatch.setattr(compare, "group_bar", group_bar)
    monkeypatch.setattr("sys.argv", ["compare.py", "Test-1b"])
    compare.main()
    out = json.loads((tmp_path / "compare.json").read_text())
    assert judged == list(out["groups"]) == compared == ["order1"]  # order 2's published-grid fits are not read
    assert out["not_compared"] == {"order2": {"reason": reason, "science_file": "SOSS_order2.csv"}}
    assert out["science_files"] == ["SOSS_order1.csv", "SOSS_order2.csv"]
    assert out["pass_all"] is True
    # a failed bar keeps its verdict on disk and exits non-zero, which the queue's .failed marker rests on
    monkeypatch.setattr(compare, "group_bar", lambda *a: group_bar(*a) | {"pass": False})
    with pytest.raises(SystemExit, match=r"pass bar failed for \['order1'\]"):
        compare.main()
    assert json.loads((tmp_path / "compare.json").read_text())["pass_all"] is False
    monkeypatch.setattr(reduce, "load_settings", lambda _t, det: settings_of[det])
    monkeypatch.setattr(reduce, "render", lambda *_a: pytest.fail("a published grid was made for order 2"))
    reduce.run_stage("Test-1b", "order2", 4, "pub")  # Eureka!'s grid reader fails on one bin, so none is made
    settings_of["order1"]["not_compared"] = reason
    with pytest.raises(SystemExit, match="every detector has a not_compared reason"):
        compare.main()


def test_the_median_frame_clip_flags_a_bad_pixel_in_a_row_that_holds_a_masked_pixel(monkeypatch):
    from types import SimpleNamespace

    from eureka.S3_data_reduction import optspex

    monkeypatch.setattr(optspex, "sigma_clip", optspex.sigma_clip)  # restored after the test
    rng = np.random.default_rng(0)
    level, hot = 5000.0, 27000.0
    frame = np.ma.masked_array(level + 50.0 * rng.normal(size=(3, 200)), mask=np.zeros((3, 200), bool))
    frame[:, 50] = hot                      # one bad pixel per row
    frame[1, 10] = np.ma.masked             # row 1 also holds a masked pixel, as every real row does
    error = np.ma.masked_array(np.full(frame.shape, 70.0), mask=frame.mask)
    grid = SimpleNamespace(x=np.arange(200), y=np.arange(3))
    meta = SimpleNamespace(window_len=13, median_thresh=5)

    reduce.repair_median_frame_clip()
    clean = optspex.get_clean(grid, meta, None, frame, error)

    assert np.all(np.abs(clean[:, 50] - level) < 200.0)


def test_the_gain_map_is_cut_where_the_science_subarray_starts(tmp_path, monkeypatch):
    from types import SimpleNamespace

    import xarray as xr
    from astropy.io import fits
    from eureka.S3_data_reduction import bright2flux

    monkeypatch.setattr(bright2flux, "dn2electrons", bright2flux.dn2electrons)  # restored after the test
    rows, cols = np.mgrid[0:40, 0:60]
    gain_file = tmp_path / "gain.fits"
    fits.PrimaryHDU((1000.0 * rows + cols), fits.Header({"SUBSTRT1": 1, "SUBSTRT2": 897})).writeto(gain_file)
    ny, nx = 8, 60
    ones = np.ones((2, ny, nx))
    data = xr.Dataset({name: (("time", "y", "x"), ones.copy()) for name in ("flux", "err", "v0")})
    data.attrs.update(mhdr={"SUBSTRT1": 1, "SUBSTRT2": 907, "SUBSIZE1": nx, "SUBSIZE2": ny}, shdr={"DISPAXIS": 1})
    meta = SimpleNamespace(gain=None, gainfile=str(gain_file), expand=1, ywindow=[0, ny], xwindow=[0, nx],
                           verbose=False)
    log = SimpleNamespace(writelog=lambda *args, **kwargs: None)

    reduce.repair_gain_map_cut()
    reduce.repair_gain_map_cut()  # a second call must not wrap the repair again
    data = bright2flux.dn2electrons(data, meta, log)

    # the science subarray starts 10 rows and 0 columns into the map; the shipped cut starts at row 11, column 1
    assert np.array_equal(data.flux.values[0], (1000.0 * rows + cols)[10:10 + ny, :nx])
    assert np.array_equal(data.v0.values[0], data.flux.values[0] ** 2)
    assert meta.gain is None


def test_a_stage3_run_of_an_older_recipe_is_refused(tmp_path):
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    run = tmp_path / "nrs1" / "Stage3" / "S3_test_run1"
    for variant in ("sci", "pub"):
        stage4(tmp_path, "nrs1", variant, np.arange(3.0), np.ones(3))
    (tmp_path / "orbit.json").write_text("{}")
    done = (run / reduce.STAGE3_COMPLETE).stat().st_mtime
    lc = {v: tmp_path / "nrs1" / f"Stage4_{v}" / "S4_test_run1" / "ap4_bg8" / "S4_test_LCData.h5" for v in ("sci", "pub")}
    for path, age in ((lc["sci"], 10.0), (lc["pub"], 10.0), (tmp_path / "orbit.json", 20.0)):
        os.utime(path, (done + age, done + age))
    assert reduce.newest_dir(tmp_path, "nrs1", "Stage3", REVISION) == "nrs1/Stage3/S3_test_run1/"
    assert compare.stage3_revision(tmp_path, ["nrs1"], ["nrs1"], REVISION) == REVISION

    # Stage 3 run again alone: the light curves and fits on disk are of the earlier run
    os.utime(lc["pub"], (done - 10.0, done - 10.0))
    with pytest.raises(ValueError, match="older than the newest Stage 3 run"):
        compare.stage3_revision(tmp_path, ["nrs1"], ["nrs1"], REVISION)
    os.utime(lc["pub"], (done + 30.0, done + 30.0))
    with pytest.raises(ValueError, match="orbit.json is older"):
        compare.stage3_revision(tmp_path, ["nrs1"], ["nrs1"], REVISION)
    os.utime(lc["pub"], (done + 10.0, done + 10.0))

    # a record of this revision without the column list
    (run / reduce.STAGE3_COMPLETE).write_text(json.dumps({"stage3_revision": REVISION}) + "\n")
    assert not reduce.stage3_is_current(str(run), REVISION)

    # the record as written before the Stage 3 repairs: no revision
    (run / reduce.STAGE3_COMPLETE).write_text(json.dumps({"target": "x", "detector": "nrs1", "stage": 3}) + "\n")

    assert not reduce.stage3_is_current(str(run), REVISION)
    with pytest.raises(RuntimeError, match="older Stage 1-3 recipe"):
        reduce.newest_dir(tmp_path, "nrs1", "Stage3", REVISION)
    with pytest.raises(RuntimeError, match="older Stage 1-3 recipe"):
        compare.stage3_revision(tmp_path, ["nrs1"], ["nrs1"], REVISION)


@pytest.mark.parametrize(("case", "error", "message"), [
    ("no_output", FileNotFoundError, "no output under"),
    ("no_revision", ValueError, "read only against its mode's stage3_revision"),
    ("unfinished", FileNotFoundError, f"S3_test_run2 has no {reduce.STAGE3_COMPLETE} file: it did not finish")])
def test_stage3_output_is_read_only_when_finished_and_checked_against_its_revision(tmp_path, case, error, message):
    """Stage 4 reads no Stage 3 folder that is missing, unchecked against the revision, or still being written."""
    if case != "no_output":
        stage3(tmp_path, "nrs1", np.ones(N_INT))
    if case == "unfinished":  # a later Stage 3 run that has not written its completion file
        later = tmp_path / "nrs1" / "Stage3" / "S3_test_run2"
        (later / "ap4_bg8").mkdir(parents=True)
        newer = (tmp_path / "nrs1" / "Stage3" / "S3_test_run1").stat().st_mtime + 10.0
        os.utime(later, (newer, newer))
    with pytest.raises(error, match=message):
        reduce.newest_dir(tmp_path, "nrs1", "Stage3", None if case == "no_revision" else REVISION)


def test_static_flag_rule_masks_a_column_flagged_on_the_trace_and_its_neighbours(tmp_path):
    """Only a pixel flagged in every integration, within one row of the trace, masks its column and the two beside."""
    n_int, ny, nx = 4, 32, 400
    trace = np.round(10 + 6 * np.arange(nx) / nx).astype(int)  # tilted, as on the detector
    sci = np.ones((n_int, ny, nx))
    sci[:, trace, np.arange(nx)] = 1000.0
    dq = np.zeros((n_int, ny, nx), dtype=np.uint32)
    dq[:, trace[120] + 1, 120] = reduce.DO_NOT_USE      # beside the trace, every integration: masked with 119 and 121
    dq[:, trace[200] + 5, 200] = reduce.DO_NOT_USE      # far from the trace: kept
    dq[:2, trace[250], 250] = reduce.DO_NOT_USE         # on the trace, half of the integrations: kept
    dq[:, trace[300] - 1, 300] = 4                      # another data-quality bit: kept
    sci[:, trace[160] + 9, 160] = 5000.0                # an unflagged hot pixel far from the trace ...
    dq[:, trace[160] + 9 - 1, 160] = reduce.DO_NOT_USE  # ... with a flagged pixel beside it: kept
    dq[:, trace[60], 60] = reduce.DO_NOT_USE            # outside the window: not listed
    write_calints(tmp_path / "x_calints.fits", sci, dq, 1)

    assert reduce.static_dq_columns([str(tmp_path / "x_calints.fits")], [100, 390], [1, 30]) == [119, 120, 121]
    # MIRI LRS disperses along array rows (DISPAXIS 2): the same images transposed give the same detector indices,
    # read in ywindow (Eureka! labels MIRI's x with detector rows)
    write_calints(tmp_path / "miri_calints.fits", np.swapaxes(sci, 1, 2), np.swapaxes(dq, 1, 2), 2)
    assert reduce.static_dq_columns([str(tmp_path / "miri_calints.fits")], [1, 30], [100, 390]) == [119, 120, 121]
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(sci, name="SCI"), fits.ImageHDU(dq, name="DQ")]).writeto(
        tmp_path / "noaxis_calints.fits")
    with pytest.raises(ValueError, match="DISPAXIS None"):
        reduce.static_dq_columns([str(tmp_path / "noaxis_calints.fits")], [100, 390], [1, 30])

    # A flagged trace pixel in the first or last window column, on a trace one row wide: the column's own brightest
    # row is then noise, and the rows of its neighbours must place the trace.
    sci = np.random.default_rng(3).normal(0.0, 1.0, (n_int, ny, nx))
    sci[:, 15, :] += 1000.0
    for column, expected in ((100, [100, 101]), (389, [388, 389])):
        dq = np.zeros((n_int, ny, nx), dtype=np.uint32)
        dq[:, 15, column] = reduce.DO_NOT_USE
        path = tmp_path / f"edge{column}_calints.fits"
        write_calints(path, sci, dq, 1)
        assert reduce.static_dq_columns([str(path)], [100, 390], [1, 30]) == expected

    empty = tmp_path / "empty_calints.fits"
    write_calints(empty, sci[:0], dq[:0], 1)
    with pytest.raises(ValueError, match="no integration to read"):
        reduce.static_dq_columns([str(empty)], [100, 390], [1, 30])


def test_bin_membership_is_decided_in_float32_as_eureka_does(tmp_path):
    # A column stored as float32(3.3) is 3.29999995 um in float64: Eureka!'s Stage 4 puts it in the bin from 3.3,
    # so that bin keeps a usable column when the other one (3.35 um) is masked
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    spec = tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5"
    with h5py.File(spec, "a") as f:
        f["x"], f["wave_1d"] = np.arange(600, 603), np.array([3.25, 3.3, 3.35], dtype=np.float32)
    grid = tmp_path / "grid.txt"
    np.savetxt(grid, [[3.25, 0.1], [3.35, 0.1]])
    s = {"detector": "nrs1", "sci_bins": str(grid), "stage3_revision": REVISION, "fit_band_um": [],
         "masked_wavelengths_um": []}
    path, _, _ = reduce.write_bins(s, tmp_path, "sci", [602])
    assert np.allclose(np.loadtxt(path), [[3.2, 3.3], [3.3, 3.4]])


def write_calints(path, sci: np.ndarray, dq: np.ndarray, dispaxis: int) -> None:
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(sci, fits.Header({"DISPAXIS": dispaxis}), name="SCI"),
                  fits.ImageHDU(dq, name="DQ")]).writeto(path)


def test_a_bin_with_every_column_masked_is_refused(tmp_path):
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    spec = tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5"
    with h5py.File(spec, "a") as f:
        f["x"], f["wave_1d"] = np.arange(600, 700), np.linspace(3.0, 3.99, 100)
    s = {"detector": "nrs1", "sci_bins": "R100:3.2:3.6", "stage3_revision": REVISION, "fit_band_um": [],
         "masked_wavelengths_um": []}
    path, lo, hi = reduce.write_bins(s, tmp_path, "sci", [640, 641])
    assert (lo, hi) == pytest.approx((3.2, 3.2 * reduce.CONSTANT_R_RATIO**11))
    inside_first_bin = [int(x) for x in 600 + np.flatnonzero((np.linspace(3.0, 3.99, 100) >= 3.2)
                                                             & (np.linspace(3.0, 3.99, 100) < 3.2 * reduce.CONSTANT_R_RATIO))]
    with pytest.raises(ValueError, match="masks every column"):
        reduce.write_bins(s, tmp_path, "sci", inside_first_bin)

    # a published mask drops a bin it covers whole and keeps one it covers in part, on either grid
    in_first = np.linspace(3.0, 3.99, 100)[np.array(inside_first_bin) - 600]
    one_and_a_half = [[float(in_first.min()), float(in_first.max()) + 0.015]]
    masked_settings = dict(s, masked_wavelengths_um=one_and_a_half)
    path, lo, hi = reduce.write_bins(masked_settings, tmp_path, "sci", [])
    assert lo == pytest.approx(3.2 * reduce.CONSTANT_R_RATIO)
    assert len(np.loadtxt(path)) == 10
    # Eureka! 1.4 cannot read a grid of one bin, and a grid of none has no white-light band
    for keep, mask_top in ((1, float(np.loadtxt(path)[-1, 0]) - 1e-4), (0, 9.0)):
        with pytest.raises(ValueError, match=f"{keep} bins remain"):
            reduce.write_bins(dict(s, masked_wavelengths_um=[[3.0, mask_top]]), tmp_path, "sci", [])
    # a science grid with a gap is written as it is: each bin's limb darkening is its own (repair_ld_bands)
    gapped = tmp_path / "gapped.txt"
    np.savetxt(gapped, [[3.25, 0.1], [3.35, 0.1], [3.55, 0.1]])
    path, _, _ = reduce.write_bins(dict(s, sci_bins=str(gapped)), tmp_path, "sci", [])
    assert np.allclose(np.loadtxt(path), [[3.2, 3.3], [3.3, 3.4], [3.5, 3.6]])
    # centres and widths that miss a shared edge by one rounding step are one contiguous grid: the first bin ends at
    # 3.2999996 um (written 3.300000) and the second starts at 3.3000006 um (written 3.300001)
    touching = tmp_path / "touching.txt"
    np.savetxt(touching, [[3.2499996, 0.1], [3.3500003, 0.0999994], [3.45, 0.1]], fmt="%.7f")
    path, _, _ = reduce.write_bins(dict(s, sci_bins=str(touching)), tmp_path, "sci", [])
    written = np.loadtxt(path)
    assert np.array_equal(written[1:, 0], written[:-1, 1])


def test_a_published_bin_the_mask_removed_is_refused_unless_excluded():
    """The pass bar refuses a published bin in the fit band that the mask left without a fit, unless it is listed."""
    s = {"detector": "order1", "fit_band_um": [1.0, 2.0], "masked_wavelengths_um": [[1.50, 1.52]],
         "pass_bar_excluded_um": []}
    removed, elsewhere, outside = [1.505, 1.515], [1.70, 1.71], [2.10, 2.11]
    compare.check_masked_bins("T", s, [elsewhere, outside])  # missing for other reasons: reported, not refused
    with pytest.raises(ValueError, match=r"published bins \[\[1\.505, 1\.515\]\]"):
        compare.check_masked_bins("T", s, [removed, elsewhere])
    compare.check_masked_bins("T", dict(s, pass_bar_excluded_um=[[1.50, 1.52]]), [removed, elsewhere])


def test_stage4_limb_darkening_comes_from_the_driver_model(tmp_path):
    """The rendered Stage 4 file points Eureka! at the driver's model, and Eureka! reads it back as written.

    The model star follows the quadratic law exactly, with u1 stepping at 4 um, so Eureka!'s fit must return the
    coefficients of each bin's side: a flipped mu axis or a wrong wavelength unit would not.
    """
    u1_blue, u1_red, u2, step_um = 0.08, 0.12, 0.18, 4.0
    wave_aa = np.arange(27000.0, 53000.0, 100.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])  # ExoTiC-LD's order
    u1 = np.where(wave_aa < 40000.0, u1_blue, u1_red)[:, None]  # the step in angstroms, written out
    intensity = (1.0 + wave_aa / 1e5)[:, None] * (1.0 - u1 * (1.0 - mus) - u2 * (1.0 - mus) ** 2)
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    with h5py.File(tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5", "a") as f:
        f["x"], f["wave_1d"] = np.arange(700, 1900), np.linspace(2.9, 5.1, 1200)
    s = dict(reduce.load_settings("WASP-166b", "nrs1"), sci_bins="R100:3.6:4.4", exotic_ld_direc=str(tmp_path))
    ecf_dir = tmp_path / "ecf"
    reduce.render(s, 4, tmp_path, ecf_dir, "sci")
    prefetch_ld.write_intensity_file(ecf_dir / reduce.LD_MODEL_FILE, wave_aa, mus, intensity, "test")
    (tmp_path / "Sensitivity_files").mkdir()
    np.savetxt(tmp_path / "Sensitivity_files" / "JWST_NIRSpec_G395M_throughput.csv",
               np.column_stack([wave_aa, np.ones_like(wave_aa)]), delimiter=",", header="wave,tp", comments="")

    meta = MetaClass(str(ecf_dir), f"S4_{s['label']}.ecf")
    assert (meta.exotic_ld_grid, meta.custom_si_grid) == ("custom", str(ecf_dir / reduce.LD_MODEL_FILE))
    lo, hi = np.loadtxt(meta.wave_input, unpack=True)
    meta.__dict__.update(inst="nirspec", filter="G395M", isplots_S4=0, verbose=False, exotic_ld_file=None,
                         wave_low=lo, wave_hi=hi, nspecchan=lo.size)
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    quad = generate_LD.exotic_ld(meta, spec, SimpleNamespace(writelog=lambda *_a, **_k: None))[1]
    blue, red = np.append(lo[1:], hi[-1]) <= step_um, lo >= step_um  # Eureka!'s band ends at the next lower edge
    assert min(blue.sum(), red.sum()) > 5
    assert np.allclose(quad[blue], [u1_blue, u2], rtol=0, atol=1e-8)
    assert np.allclose(quad[red], [u1_red, u2], rtol=0, atol=1e-8)


def test_limb_darkening_of_a_bin_before_a_gap_is_its_own(tmp_path, monkeypatch):
    """Eureka! 1.4 runs a band to the next bin's lower edge; repaired, a bin before a gap stops at its own edge.

    The model star follows the quadratic law with u1 stepping at 4 um. The first bin ends at 3.9 um and the next
    starts at 4.1 um, so as shipped its band crosses the step and mixes the two u1; repaired it is u1_blue exactly.
    On a contiguous grid the repaired coefficients equal the shipped ones.
    """
    u1_blue, u1_red, u2 = 0.08, 0.12, 0.18
    wave_aa = np.arange(27000.0, 53000.0, 100.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])
    u1 = np.where(wave_aa < 40000.0, u1_blue, u1_red)[:, None]
    intensity = (1.0 + wave_aa / 1e5)[:, None] * (1.0 - u1 * (1.0 - mus) - u2 * (1.0 - mus) ** 2)
    model = tmp_path / reduce.LD_MODEL_FILE
    prefetch_ld.write_intensity_file(model, wave_aa, mus, intensity, "test")
    (tmp_path / "Sensitivity_files").mkdir()
    np.savetxt(tmp_path / "Sensitivity_files" / "JWST_NIRSpec_G395M_throughput.csv",
               np.column_stack([wave_aa, np.ones_like(wave_aa)]), delimiter=",", header="wave,tp", comments="")

    def meta(lo, hi):
        return SimpleNamespace(exotic_ld_file=None, inst="nirspec", filter="G395M", exotic_ld_grid="custom",
                               custom_si_grid=str(model), exotic_ld_direc=str(tmp_path), minmu=0.1, isplots_S4=0,
                               verbose=False, wave_low=np.array(lo), wave_hi=np.array(hi), nspecchan=len(lo))

    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    gapped = ([3.8, 4.1], [3.9, 4.2])
    contiguous = ([3.6, 3.7, 3.8], [3.7, 3.8, 3.9])
    monkeypatch.setattr(generate_LD, "exotic_ld", generate_LD.exotic_ld)  # restored after the test
    shipped_gapped = generate_LD.exotic_ld(meta(*gapped), spec, log)[1]
    shipped_contiguous = generate_LD.exotic_ld(meta(*contiguous), spec, log)
    assert not np.allclose(shipped_gapped[0], [u1_blue, u2], rtol=0, atol=1e-3)  # the band crossed the step
    ld_repairs.repair_ld_bands()
    m = meta(*gapped)
    repaired = generate_LD.exotic_ld(m, spec, log)
    assert np.allclose(repaired[1], [[u1_blue, u2], [u1_red, u2]], rtol=0, atol=1e-8)
    assert m.nspecchan == 2  # the meta is handed back as it came
    assert list(m.wave_low) == gapped[0]
    assert [c.shape[0] for c in repaired] == [2] * 6
    for a, b in zip(generate_LD.exotic_ld(meta(*contiguous), spec, log), shipped_contiguous, strict=True):
        np.testing.assert_array_equal(a, b)


def test_limb_darkening_band_is_integrated_whole(tmp_path, monkeypatch):
    """ExoTiC-LD 3.2.1 integrates a band only between its first and last throughput sample; repaired, all of it.

    The model star has the MPS-ATLAS rows around 1 um: 20 A apart up to 9990 A, then 50 A apart from 10025 A, each
    the mean of its interval (edges 9980, 10000, 10050, ... A: the rows are not centred on the midpoints between
    them), with linear-law u alternating 0.2 and 0.6 from row to row. The throughput rises linearly and is sampled
    every 39.68 A, as the SOSS order-1 file is. The band 9985-10070 A starts and ends inside an interval. Its exact u
    is each row's u weighted by the throughput integrated over the row's part of the band. As shipped, only
    10006.2-10045.9 A, between the two throughput samples in the band, is used.
    """
    band_um = ([0.9985], [1.007])
    wave_aa = np.concatenate([np.arange(8010.0, 10000.0, 20.0), np.arange(10025.0, 11000.0, 50.0)])
    half_aa = np.where(wave_aa < 10000.0, 10.0, 25.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])
    u = 0.4 + 0.2 * (-1.0) ** np.arange(wave_aa.size)
    model = tmp_path / reduce.LD_MODEL_FILE
    prefetch_ld.write_intensity_file(model, wave_aa, mus, 1.0 - u[:, None] * (1.0 - mus), "test")
    (tmp_path / "Sensitivity_files").mkdir()
    tp_aa = 8300.0 + 39.68 * np.arange(70)

    def tp(x):
        return 1.0 + (x - 8300.0) / 1000.0

    np.savetxt(tmp_path / "Sensitivity_files" / "JWST_NIRISS_SOSSo1_throughput.csv",
               np.column_stack([tp_aa, tp(tp_aa)]), delimiter=",", header="wave,tp", comments="")
    meta = SimpleNamespace(exotic_ld_file=None, inst="niriss", s4_order=1, exotic_ld_grid="custom",
                           custom_si_grid=str(model), exotic_ld_direc=str(tmp_path), minmu=0.1, isplots_S4=0,
                           verbose=False, wave_low=np.array(band_um[0]), wave_hi=np.array(band_um[1]), nspecchan=1)
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    a, b = band_um[0][0] * 1e4, band_um[1][0] * 1e4
    lo, hi = np.clip(wave_aa - half_aa, a, b), np.clip(wave_aa + half_aa, a, b)
    weight = (hi - lo) * tp(0.5 * (lo + hi))  # exact for a linear throughput
    exact = np.sum(u * weight) / np.sum(weight)
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)  # restored
    assert generate_LD.exotic_ld(meta, spec, log)[0][0, 0] - exact > 0.05  # as shipped: 0.4941 against 0.4351
    ld_repairs.repair_ld_integration()
    assert generate_LD.exotic_ld(meta, spec, log)[0][0, 0] == pytest.approx(exact, abs=1e-9)


@pytest.mark.parametrize(("band_aa", "message"), [((0.9985, 1.007), "misses the throughput"),  # given in um
                                                  ((10960.0, 11050.0), "leaves the stellar model")])
def test_a_limb_darkening_band_outside_the_throughput_or_the_model_is_refused(monkeypatch, band_aa, message):
    """The repaired integration refuses a band it would otherwise clip to nothing or extrapolate the model over."""
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)  # restored
    ld_repairs.repair_ld_integration()
    wave_aa = np.arange(8010.0, 10990.0, 20.0)  # model rows to 10970 A, inside the throughput's 8000-12000 A
    mus = np.array([1.0, 0.5])
    star = SimpleNamespace(stellar_wavelengths=wave_aa, stellar_intensities=np.ones((wave_aa.size, mus.size)))
    tp_aa = np.arange(8000.0, 12000.5, 40.0)
    with pytest.raises(ValueError, match=message):
        StellarLimbDarkening._integrate_I_mu(star, list(band_aa), "custom", tp_aa, np.ones(tp_aa.size))


def test_stage4_runs_eureka_with_both_limb_darkening_repairs(tmp_path, monkeypatch):
    """Eureka!'s Stage 4, called by run_stage, finds both limb-darkening repairs installed."""
    from eureka.S4_generate_lightcurves import s4_genLC  # noqa: PLC0415  (Stage 4 itself, imported by run_stage)

    monkeypatch.setattr(generate_LD, "exotic_ld", generate_LD.exotic_ld)  # both restored after the test
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)

    def installed():
        return (getattr(generate_LD.exotic_ld, "own_bands", False),
                getattr(StellarLimbDarkening._integrate_I_mu, "whole_band", False))

    assert installed() == (False, False)
    seen = []
    s = {"mode": "SOSS", "not_compared": "", "exotic_ld_direc": str(tmp_path), "feh": 0.0, "teff": 5000,
         "logg": 4.5, "ld_mode": "JWST_NIRISS_SOSSo1", "label": "test_order1", "eureka_repairs": False}
    monkeypatch.setattr(s4_genLC, "genlc", lambda *_a, **_k: seen.append(installed()))
    monkeypatch.setattr(reduce, "load_settings", lambda _t, _det: s)
    monkeypatch.setattr(reduce, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(reduce.subprocess, "run", lambda *_a, **_k: None)  # the model prefetch
    monkeypatch.setattr(reduce, "render", lambda *_a: None)
    monkeypatch.setattr(reduce, "check_ld_rows", lambda *_a: None)
    reduce.run_stage("Test-1b", "order1", 4, "sci")
    assert seen == [(True, True)]


def test_a_bin_far_from_every_model_row_is_refused(tmp_path):
    """MPS-ATLAS has no row between 10.02 and 20 um: a bin there would take the 10.02 um limb darkening."""
    rows_um = np.concatenate([np.arange(2.8, 10.03, 0.02), [20.0]])
    model = tmp_path / "model.txt"
    prefetch_ld.write_intensity_file(model, rows_um * prefetch_ld.AA_PER_UM, np.array([1.0, 0.5]),
                                     np.ones((rows_um.size, 2)), "test")
    np.savetxt(tmp_path / "ok.txt", [[3.995, 4.005], [4.005, 4.015], [9.9, 10.0]])
    reduce.check_ld_rows(model, tmp_path / "ok.txt")  # a narrow bin with no row inside is allowed
    np.savetxt(tmp_path / "far.txt", [[9.9, 10.0], [10.0, 10.2], [10.2, 10.4]])
    with pytest.raises(ValueError, match=r"centred at \[10\.1, 10\.3\] um"):
        reduce.check_ld_rows(model, tmp_path / "far.txt")


LD_DIREC = reduce.load_settings("WASP-166b", "nrs1")["exotic_ld_direc"]


@pytest.mark.skipif(
    not (Path(LD_DIREC) / reduce.LD_GRID).is_dir(),
    reason="the limb-darkening grid files are not on this machine, and the test must not download them",
)
@pytest.mark.parametrize("target", ["WASP-166b", "WASP-15b"])  # WASP-15 lies on a grid plane (6300 K)
def test_the_model_is_exotic_lds_own_trilinear_interpolation(target):
    """The driver's model equals the public constructor's trilinear model, and is not the nearest node."""
    s = reduce.load_settings(target, "nrs1")
    star = (s["feh"], s["teff"], s["logg"])
    wave, mus, intensity = prefetch_ld.interpolated_model(LD_DIREC, reduce.LD_GRID, *star)
    public = StellarLimbDarkening(*star, reduce.LD_GRID, LD_DIREC, interpolate_type="trilinear", verbose=0)
    nearest = StellarLimbDarkening(*star, reduce.LD_GRID, LD_DIREC, interpolate_type="nearest", verbose=0)
    assert np.array_equal(wave, public.stellar_wavelengths)
    assert np.array_equal(mus, public.mus)
    assert np.array_equal(intensity, public.stellar_intensities)
    assert not np.allclose(intensity, nearest.stellar_intensities, rtol=1e-4)


def test_a_host_the_grid_cannot_interpolate_is_refused(tmp_path):
    with pytest.raises(ValueError, match="does not bracket"):
        prefetch_ld.interpolated_model(str(tmp_path), reduce.LD_GRID, 0.0, 20000, 4.5)  # the grid ends at 9000 K


def nircam_settings(mode: str) -> dict:
    """Return the settings of a visit of one NIRCam mode: the F322W2 target with that mode's tables."""
    table = reduce.load_targets()["defaults"]
    mode_keys = {k: v for k, v in table[mode].items() if not isinstance(v, dict)}
    return dict(reduce.load_settings("WASP-39b_F322W2", "nrcalong"), mode=mode, **mode_keys, **table[mode]["nrcalong"])


@pytest.mark.parametrize(("mode", "spec_hw", "bg_hw"), [("F322W2", 9, 14), ("F444W", 5, 15)])
def test_nircam_control_files_carry_the_decided_recipe(tmp_path, monkeypatch, mode, spec_hw, bg_hw):
    """Eureka! reads the NIRCam files as the recipe has them (extensive_methods.md "Where a setting comes from")."""
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 3.0, 4.0))
    s = nircam_settings(mode)
    assert (s["template_set"], s["eureka_repairs"], s["start_trim_s"]) == ("nircam", False, 1800)
    meta = {}
    for stage in (1, 2, 3, 4):
        reduce.render(s, stage, tmp_path, tmp_path / f"s{stage}", "sci" if stage == 4 else "")
        meta[stage] = MetaClass(str(tmp_path / f"s{stage}"), f"S{stage}_{s['label']}.ecf")
    assert (meta[1].grouplevel_bg, meta[1].suffix) == (False, "nrcalong_uncal")
    m2 = S2MetaClass(str(tmp_path / "s2"), f"S2_{s['label']}.ecf")
    m2.set_defaults()  # skip_bkg_subtract is left to Eureka!'s default
    assert (m2.skip_flat_field, m2.skip_photom, m2.skip_srctype, m2.skip_bkg_subtract) == (False, True, True, True)
    m3 = meta[3]
    assert (m3.poly_wavelength, m3.bg_row_by_row, m3.record_ypos) == (True, False, True)
    assert (m3.spec_hw, m3.bg_hw, m3.xwindow, m3.ywindow) == (spec_hw, bg_hw, s["xwindow"], s["ywindow"])
    assert (m3.bg_method, m3.bg_thresh, m3.window_len) == ("median", [5, 5], 13)
    assert m3.nfiles >= 1000  # the median frame is made from every file of a visit
    m4 = meta[4]
    assert (m4.exotic_ld_grid, m4.sigma, m4.box_width, m4.maxiters) == ("custom", 5, 5, 20)


@pytest.mark.parametrize("mode", ["F322W2", "F444W"])
def test_nircam_science_bins_lie_inside_the_limb_darkening_throughput(mode):
    """A bin outside the ExoTiC-LD throughput file would take its limb darkening from a band it does not cover."""
    s = nircam_settings(mode)
    path = Path(s["exotic_ld_direc"]) / "Sensitivity_files" / f"{s['ld_mode']}_throughput.csv"
    if not path.exists():
        pytest.skip(f"{path} is not on this machine, and the test must not download it")
    wave_um = np.loadtxt(path, delimiter=",", usecols=0) / prefetch_ld.AA_PER_UM
    lo, hi = reduce.bin_edges(s["sci_bins"])
    assert wave_um.min() <= lo.min()
    assert hi.max() <= wave_um.max()


@pytest.mark.parametrize("target", [k for k, v in reduce.load_targets().items()
                                    if isinstance(v, dict) and v.get("mode") in ("F322W2", "F444W")])
def test_nircam_published_bins_past_the_throughput_are_cut(target):
    """A published bin past the red end of the ExoTiC-LD throughput is cut by the fit band (WASP-107b's runs past)."""
    s = reduce.load_settings(target, "nrcalong")
    path = Path(s["exotic_ld_direc"]) / "Sensitivity_files" / f"{s['ld_mode']}_throughput.csv"
    if not path.exists():
        pytest.skip(f"{path} is not on this machine, and the test must not download it")
    red_end_um = np.loadtxt(path, delimiter=",", usecols=0).max() / prefetch_ld.AA_PER_UM
    lo, hi = reduce.bin_edges(s["pub_file"])
    kept = reduce.in_fit_band(s["fit_band_um"], lo, hi)
    assert hi[kept].max() <= red_end_um + 10.0**-reduce.BIN_EDGE_DECIMALS


def test_miri_control_files_carry_the_decided_recipe(tmp_path, monkeypatch):
    """Eureka! reads the MIRI LRS files as the recipe has them, with the gain file named in the Stage 2 header."""
    s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
    assert (s["template_set"], s["eureka_repairs"], s["start_trim_s"], s["fit_band_um"]) == ("miri", False, 144,
                                                                                              [5.0, 10.0])
    gain = tmp_path / "crds" / "references" / "jwst" / "miri" / "jwst_miri_gain_0042.fits"
    gain.parent.mkdir(parents=True)
    fits.PrimaryHDU().writeto(gain)
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    stage2 = tmp_path / "mirimage" / "Stage2" / "S2_test_run1"
    stage2.mkdir(parents=True)
    for k in (1, 2):
        fits.PrimaryHDU(header=fits.Header({"R_GAIN": "crds://jwst_miri_gain_0042.fits"})).writeto(
            stage2 / f"seg{k}_mirimage_calints.fits")
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 5.0, 10.0))
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: (
        "mirimage/Stage2/S2_test_run1/" if folder == "Stage2" else f"{det}/{folder}/run/"))
    meta = {}
    for stage in (1, 2, 3, 4):
        reduce.render(s, stage, tmp_path, tmp_path / f"s{stage}", "sci" if stage == 4 else "")
        meta[stage] = MetaClass(str(tmp_path / f"s{stage}"), f"S{stage}_{s['label']}.ecf")
    m1 = meta[1]
    assert (m1.skip_firstframe, m1.skip_lastframe, m1.grouplevel_bg, m1.suffix) == (True, False, False,
                                                                                     "mirimage_uncal")
    assert (m1.jump_rejection_threshold, m1.minimum_sigclip_groups) == (7.0, s["min_file_integrations"])
    assert (meta[2].skip_flat_field, meta[2].skip_photom, meta[2].skip_srctype) == (False, True, False)
    m3 = meta[3]
    assert (m3.gainfile, m3.spec_hw, m3.bg_hw, m3.window_len, m3.p7thresh) == (str(gain), 5, 11, 7, 10)
    assert (m3.xwindow, m3.ywindow, m3.nfiles) == ([11, 60], [140, 393], 100)
    assert not hasattr(m3, "gain")  # the baseline's scalar gain is gone
    m4 = meta[4]
    assert (m4.exotic_ld_grid, m4.sigma, m4.mad_sigma, m4.wave_min, m4.wave_max) == ("custom", 5, 7, 5.0, 10.0)

    # two Stage 2 files that name different gain files are refused
    fits.PrimaryHDU(header=fits.Header({"R_GAIN": "crds://jwst_miri_gain_0008.fits"})).writeto(
        stage2 / "seg3_mirimage_calints.fits")
    with pytest.raises(ValueError, match="name the gain files"):
        reduce.render(s, 3, tmp_path, tmp_path / "s3")


def test_a_stage1_file_too_short_to_clip_across_integrations_is_refused(tmp_path):
    """Below min_file_integrations jwst's jump step falls back to the two-point difference: the file is refused."""
    paths = []
    for k, (start, end) in enumerate(((1, 200), (201, 300), (301, 399))):
        paths.append(str(tmp_path / f"seg{k}_mirimage_uncal.fits"))
        fits.PrimaryHDU(header=fits.Header({"INTSTART": start, "INTEND": end})).writeto(paths[-1])
    minimum = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")["min_file_integrations"]
    reduce.check_segment_lengths(paths[:2], minimum)  # 200 and 100 integrations
    with pytest.raises(ValueError, match=f"holds 99 integrations, fewer than min_file_integrations = {minimum}"):
        reduce.check_segment_lengths(paths, minimum)
    reduce.check_segment_lengths(paths, reduce.load_settings("WASP-15b", "nrs1")["min_file_integrations"])
    with pytest.raises(FileNotFoundError, match="no uncal file"):
        reduce.check_segment_lengths([], minimum)


def test_the_fit_band_cuts_both_grids_and_the_pass_bar(tmp_path):
    """MIRI LRS bins past 10 um are cut from both grids, and the pass bar reads only 5.0-10.0 um."""
    band = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")["fit_band_um"]
    lo = 5.0 + 0.25 * np.arange(28)  # the baseline paper's bins, 5-12 um
    hi = lo + 0.25
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    with h5py.File(tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5", "a") as f:
        f["x"], f["wave_1d"] = np.arange(140, 394), np.linspace(4.9, 12.1, 254)
    grid = tmp_path / "grid.csv"
    pd.DataFrame({"wave_low": lo, "wave_hig": hi}).to_csv(grid)
    s = {"detector": "nrs1", "sci_bins": str(grid), "pub_file": str(grid), "stage3_revision": REVISION,
         "fit_band_um": band, "masked_wavelengths_um": []}
    for variant in ("sci", "pub"):
        path, wave_min, wave_max = reduce.write_bins(s, tmp_path, variant, [])
        assert (len(np.loadtxt(path)), wave_min, wave_max) == (20, 5.0, 10.0)
    assert len(np.loadtxt(reduce.write_bins(dict(s, fit_band_um=[]), tmp_path, "sci", [])[0])) == 28
    with pytest.raises(ValueError, match="must be"):
        reduce.write_bins(dict(s, fit_band_um=[10.0, 5.0]), tmp_path, "sci", [])

    # the published spectrum drops by 1100 ppm past 10 um with small errors, as the WASP-39b one does; ours does not
    rng = np.random.default_rng(7)
    rp_pub, err = np.full(28, 0.146), np.full(28, 4e-4)
    rp_pub[lo >= 10.0] = np.sqrt(0.146**2 - 1100e-6)
    pd.DataFrame({"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err,
                  "rp/rs_err_hih": err}).to_csv(tmp_path / "pub.csv")
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    depth = 0.146**2 + 0.3 * 2 * 0.146 * err * rng.standard_normal(28)
    fake_stage5(tmp_path, "pub", np.sqrt(depth), err, lo, hi, rng)
    assert compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])["pass"] is False
    g = compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, band)
    assert g["pass"] is True and g["n_bins"] == 20
    assert g["published_bins_not_compared_um"] == [[float(a), float(b)] for a, b in zip(lo[20:], hi[20:])]


def test_the_miri_start_trim_removes_the_baselines_nine_integrations(tmp_path, monkeypatch):
    """At the cadence of WASP-39b 2783/1 (16.065 s, measured on its light curve) the trim is the baseline's 9."""
    cadence_s = 16.06496
    lc = tmp_path / "lc.h5"
    with h5py.File(lc, "w") as f:
        f["time"] = 60000.0 + np.arange(1779) * cadence_s / reduce.SECONDS_PER_DAY
    monkeypatch.setattr(reduce, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
    fit = {"orbit_ptype": "'fixed'", "time_offset": 60000.0, "t0_rel": 0.5, "t0_lo": 0, "t0_hi": 10, "inc_value": 87.0,
           "inc_lo": 0, "inc_hi": 90, "a_value": 11.0, "a_lo": 1, "a_hi": 100, "rp_start": 0.146, "rp_ptype": "'free'",
           "ramp": None}
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [])
    ecf = (ecf_dir / f"S5_{s['label']}.ecf").read_text()
    assert "manual_clip     [[0, 9]]" in ecf
    assert "lsq_tol         1e-8" in ecf  # the converged start of the MIRI fits (notes.md "MIRI pilot")


def test_a_partial_transit_is_fitted_with_the_orbit_held(tmp_path, monkeypatch):
    """A fixed-orbit visit (data from before ingress to mid-transit minus 0.03 d) fits only Rp/R* and the baseline."""
    import manifest
    s = dict(settings([]), fixed_orbit=True, rp_check_frac=0.3)
    tc = s["t0_bjd"] - white_fit.BJD_MINUS_BMJD  # 60000.1 BMJD; the ingress is at 60000.05
    time = 59999.95 + np.arange(N_INT) * (0.12 / N_INT)
    stage4(tmp_path, "nrs1", "sci", time, np.full(N_INT, 1e6))
    fit, _ = white_fit.white_start(s, tmp_path)
    assert fit["t0_rel"] + fit["time_offset"] == pytest.approx(tc)
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0], dict(fit, ramp=None), [])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    # Rp/R* 'white_free' (free in the white fit) is what makes Eureka! run a white-light fit with the orbit held
    assert ptypes(epf) == {"t0": "'fixed'", "inc": "'fixed'", "a": "'fixed'", "rp": "'white_free'"}
    assert eureka_fits_white(ecf_dir)
    assert "a            11.0" in epf and "inc          87.0" in epf
    with pytest.raises(ValueError, match="needs fixed_orbit"):
        white_fit.white_start(dict(s, fixed_orbit=False), tmp_path)
    with pytest.raises(ValueError, match="neither contact"):
        white_fit.white_start(dict(s, t0_start_bjd=s["t0_bjd"] + 0.2), tmp_path)

    # Eureka! lists free parameters only: the orbit of the result is the one held, and no bound is checked on it
    run = tmp_path / "nrs1" / "Stage5_white" / "S5_x" / "ap4_bg8"
    run.mkdir(parents=True)
    pd.DataFrame({"Parameter": ["rp", "c0", "scatter_mult"], "16th": [0.099, 1.0, 1.0], "50th": [0.1, 1.0, 1.1],
                  "84th": [0.101, 1.0, 1.2]}).to_csv(run / "S5_emcee_fitparams_white.csv", index=False)
    monkeypatch.setattr(white_fit, "chain_over_tau",
                        lambda *_: reduce.ChainLength(40.0, "rp", 40.0, "c0", {"rp": 40.0, "c0": 40.0}))
    out, _ = white_fit.read_white(s, tmp_path, fit, "white")
    assert (out["a_rs"], out["inc"], out["t0_bjd_tdb"]) == (11.0, 87.0, pytest.approx(s["t0_bjd"]))
    white_fit.check_white(s, fit, out)

    # the manifest takes the visit as a partial transit only with fixed_orbit
    mast = tmp_path / "mast.csv"
    pd.DataFrame([{"obs_id": "jw01234-o001_t1_nirspec_g395h", "filters": "F290LP;G395H", "t_min": time[0],
                   "t_max": time[-1]}]).to_csv(mast, index=False)
    target = {"planet": "Test-1b", "program": "1234", "obs": 1, "mode": "G395H", "period": s["period"],
              "t0_bjd": s["t0_bjd"], "t14_h": s["t14_h"], "fixed_orbit": True, "nrs1": {}}
    table = {"defaults": {"fixed_orbit": False}, "Test-1b": target}
    monkeypatch.setattr(manifest, "load_targets", lambda: table)
    monkeypatch.setattr(manifest, "PRODUCTS", tmp_path)
    monkeypatch.setattr("sys.argv", ["manifest.py", str(mast)])
    manifest.main()
    row = pd.read_csv(tmp_path / "manifest.csv").iloc[0]
    assert (row["event"], row["reduce"]) == ("partial transit, orbit fixed", "yes")
    target["fixed_orbit"] = False
    with pytest.raises(SystemExit, match="not a transit"):
        manifest.main()

    # a target table kept for an excluded visit (a reserve) gives one row, the excluded one
    table["excluded"] = [{"planet": "Test-1b", "program": "1234", "obs": 1, "reason": "a reserve"}]
    manifest.main()
    rows = pd.read_csv(tmp_path / "manifest.csv")
    assert len(rows) == 1
    assert (rows.iloc[0]["reduce"], rows.iloc[0]["reason"]) == ("no", "a reserve")
    assert reduce.load_settings("HD209458b_MIRI_LRS", "mirimage")["fixed_orbit"] is True


# The first integration (BMJD_TDB), cadence (s) and integration count of each visit of the planets added by the
# sulfur rule (WASP-107b, GJ 3470b) and of HAT-P-1b: records/planet_selection/visit_plan/visits.csv columns
# exp_start_bjd_tdb less 2400000.5, cadence_s and nints. HAT-P-1b, which that table does not list: manifest.csv's
# visit start (MJD UTC, minutes from BMJD_TDB, close enough here) and Ashtari et al. 2026 Sec. 2.1 (1336
# integrations over 6.7 h).
NEW_PLANET_VISITS = {
    "HAT-P-1b": (60632.53654, 18.05, 1336),
    "WASP-107b_G395H": (60118.28090, 18.962, 1230),
    "WASP-107b_F322W2": (59958.08215, 20.221, 1293),
    "WASP-107b_F444W": (60129.73617, 41.768, 625),
    "WASP-107b_MIRI_LRS": (59963.76971, 6.521, 4546),
    "WASP-107b_SOSS": (60106.84498, 32.984, 678),
    "GJ3470b_F322W2": (59883.61985, 12.141, 1681),
    "GJ3470b_F444W": (59886.95924, 20.221, 1009),
}


def test_every_visit_of_the_new_planets_is_rendered_below():
    table = reduce.load_targets()
    found = {k for k, v in table.items() if k not in ("defaults", "excluded")
             and v.get("planet", k) in ("HAT-P-1b", "WASP-107b", "GJ3470b")}
    assert found == set(NEW_PLANET_VISITS)


@pytest.mark.parametrize("target", sorted(NEW_PLANET_VISITS))
def test_a_new_planet_visit_loads_and_renders_stages_1_to_5(tmp_path, monkeypatch, target):
    """Every setting of the visit is present and fills its mode's templates; its events fall inside the visit."""
    start, cadence_s, nints = NEW_PLANET_VISITS[target]
    time = start + np.arange(nints) * cadence_s / reduce.SECONDS_PER_DAY
    lc = tmp_path / "lc.h5"
    with h5py.File(lc, "w") as f:
        f["time"], f["flux_white"] = time, np.ones(nints)
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    monkeypatch.setattr(reduce, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(white_fit, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "stage1_gain_file", lambda _dir: str(tmp_path / "gain.fits"))
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 3.0, 4.0))
    columns = np.arange(2048)  # a published mask is matched to the Stage 3 columns' wavelengths
    monkeypatch.setattr(reduce, "stage3_columns", lambda *_a: (columns, np.linspace(0.6, 2.9, columns.size)))
    table = reduce.load_targets()
    missing = []
    if table[target]["mode"] == "SOSS":  # Stages 1-3 of both orders: exoTEDRF's first-pass configuration
        v = soss_stage123.visit_settings(table, target)
        baseline = soss_stage123.baseline_integrations(v, time, time + cadence_s / reduce.SECONDS_PER_DAY)
        products = {"soss_timeseries": None, "outlier_maps": None, "centroids": None}
        values = soss_stage123.yaml_values(v, tmp_path / "uncal", baseline, products,
                                           soss_stage123.PAPER / v["soss_background_file"])
        text = soss_stage123.render_yaml(values, tmp_path / "run_DMS.yaml").read_text()
        assert "$" not in text
        assert yaml.safe_load(text)["st_teff"] == v["teff"]
    for det in reduce.detectors(target):
        s = reduce.load_settings(target, det)
        # the limb-darkening grid brackets the host, checked as prefetch_ld.py does, from the grid's index alone
        star = StellarGrids(s["feh"], int(s["teff"]), s["logg"], reduce.LD_GRID, str(tmp_path), prefetch_ld.REMOTE,
                            prefetch_ld.DATA_VERSION, prefetch_ld.INTERPOLATION, 0)
        assert star._get_surrounding_grid_cuboid() is not None
        grids = [s["sci_bins"]] + ([] if s["not_compared"] else [s["pub_file"]])
        for grid in grids:  # each grid keeps enough bins inside the fit band for the pass bar
            if "published_spectra/raw/" in grid and not Path(grid).exists():  # raw/ is not in git
                missing.append(grid)
                continue
            lo, hi = reduce.bin_edges(grid)
            assert reduce.in_fit_band(s["fit_band_um"], lo, hi).sum() >= compare.MIN_BINS_FOR_SLOPE
        stages = [4] if s["mode"] == "SOSS" else [1, 2, 3, 4]
        for stage in stages:
            ecf_dir = tmp_path / det / f"s{stage}"
            reduce.render(s, stage, tmp_path, ecf_dir, "sci" if stage == 4 else "")
            assert "$" not in (ecf_dir / f"S{stage}_{s['label']}.ecf").read_text()
            MetaClass(str(ecf_dir), f"S{stage}_{s['label']}.ecf")
        fit, sizes = white_fit.white_start(s, tmp_path)
        ramp = {"r1": reduce.RAMP_RATE_START} if s["ramp"] else None
        white = reduce.render_s5(s, tmp_path, "sci", "white", [0], dict(fit, ramp=ramp), sizes)
        baseline_rec = {"ramp": s["ramp"], "source": s["ramp_source"]}
        if s["ramp"]:
            baseline_rec.update(r0=1e-3, r1=30.0)
        orbit = {"detectors": {det: {"time_offset": fit["time_offset"], "t0_bmjd": fit["t0_rel"] + fit["time_offset"],
                                     "a_rs": s["a_rs"], "inc": s["inc"], "rp": s["rp_rs"], "steps": sizes,
                                     "baseline": baseline_rec}}}
        channel = reduce.render_s5(s, tmp_path, "sci", "sci/chunk00", [], reduce.channel_fit(s, orbit), sizes)
        for ecf_dir in (white, channel):
            ecf = (ecf_dir / f"S5_{s['label']}.ecf").read_text()
            assert "$" not in ecf
            assert "$" not in (ecf_dir / "S5_fit_par.epf").read_text()
            meta = MetaClass(str(ecf_dir), f"S5_{s['label']}.ecf")
            assert ("expramp" in meta.run_myfuncs) == s["ramp"]
            Parameters(str(ecf_dir), "S5_fit_par.epf")
            n_trim = int(np.count_nonzero(time - time[0] < s["start_trim_s"] / reduce.SECONDS_PER_DAY))
            clips = [[0, n_trim]] if n_trim else []
            clips += [[e["first_integration"], e["first_integration"] + e["n_removed"]]
                      for e in s["removed_integrations"]]
            for w in s["spot_windows"]:
                inside = np.flatnonzero((time >= w["start_bmjd"]) & (time <= w["end_bmjd"]))
                clips.append([int(inside[0]), int(inside[-1]) + 1])
            assert (meta.manual_clip or []) == clips
    if missing:  # everything else above was still checked
        pytest.skip(f"bin grids under data/published_spectra/raw/ not on this machine: {missing}")


def test_every_eureka_step_refuses_another_release(tmp_path, monkeypatch):
    monkeypatch.setattr(eureka, "__version__", "1.5")
    # the guard comes before the settings are read: no target is touched, and NIRCam and MIRI (no repairs) meet it
    for stage, variant in ((1, ""), (3, ""), (4, "sci")):
        with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
            reduce.run_stage("No-such-target", "mirimage", stage, variant)
    with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
        reduce.run_s5("No-such-target", "sci")
    with pytest.raises(RuntimeError, match=r"Eureka! 1\.5 is installed"):
        reduce.run_s5_chunk(str(tmp_path), "test_nrs1", "1000")


def test_reduce_loads_as_the_stage5_chunks_run_it():
    """run_s5 starts each chunk as `python -I reduce.py`, with the driver's folder off sys.path."""
    load = f"import runpy; runpy.run_path({str(reduce.DRIVER / 'reduce.py')!r}, run_name='chunk')"
    done = subprocess.run([sys.executable, "-I", "-c", load], capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr


def test_a_spot_window_out_of_order_or_without_a_source_is_refused(monkeypatch):
    table = reduce.load_targets()
    w = table["WASP-80b_MIRI_LRS"]["spot_windows"][0]
    for bad in (dict(w, end_bmjd=w["start_bmjd"]), dict(w, source=" ")):
        table["WASP-80b_MIRI_LRS"]["spot_windows"] = [bad]
        monkeypatch.setattr(reduce, "load_targets", lambda t=table: t)
        with pytest.raises(ValueError, match="spot window"):
            reduce.load_settings("WASP-80b_MIRI_LRS", "mirimage")


def test_every_target_lists_its_modes_detectors():
    table = reduce.load_targets()
    for target, t in table.items():
        if not isinstance(t, dict) or "mode" not in t:
            continue
        mode = table["defaults"][t["mode"]]
        want = sorted(k for k, v in mode.items() if isinstance(v, dict))
        got = reduce.detectors(target)
        if t["mode"] == "SOSS" and got == ["order1"]:
            continue  # a SUBSTRIP96 visit holds order 1 only
        if want:
            assert got == want, target


def test_compare_refuses_a_negative_published_error(tmp_path):
    """A signed lower error would shrink the summed error; it is refused, not summed."""
    slope_case(tmp_path, 60, 0.0, 0.3, 2e-4)
    pub = pd.read_csv(tmp_path / "pub.csv", index_col=0)
    pub["rp/rs_err_low"] *= -1
    pub.to_csv(tmp_path / "pub.csv")
    with pytest.raises(ValueError, match="negative values"):
        compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50, KEPT, [])


@pytest.mark.parametrize(("target", "det", "repaired"), [("WASP-39b", "nrs1", True),
                                                         ("WASP-39b_F322W2", "nrcalong", False),
                                                         ("WASP-39b_MIRI_LRS", "mirimage", False)])
def test_stage3_applies_the_repairs_by_mode_and_records_its_recipe(tmp_path, monkeypatch, target, det, repaired):
    calls = []
    monkeypatch.setattr(reduce, "topdir_of", lambda t: tmp_path)
    monkeypatch.setattr(reduce, "render", lambda *a: None)
    monkeypatch.setattr(reduce, "repair_gain_map_cut", lambda: calls.append("gain"))
    monkeypatch.setattr(reduce, "repair_median_frame_clip", lambda: calls.append("clip"))
    monkeypatch.setattr(reduce, "static_dq_columns", lambda *a: [7, 8])
    monkeypatch.setattr(reduce, "newest_dir", lambda *a: Path(det) / "Stage2")

    def fake_reduce(label, ecf_path):
        (tmp_path / det / "Stage3" / "S3_run1").mkdir(parents=True)

    monkeypatch.setattr(reduce.importlib, "import_module", lambda name: SimpleNamespace(reduce=fake_reduce))
    reduce.run_stage(target, det, 3)
    assert calls == (["gain", "clip"] if repaired else [])
    rec = json.loads((tmp_path / det / "Stage3" / "S3_run1" / reduce.STAGE3_COMPLETE).read_text())
    assert rec["stage3_revision"] == reduce.load_settings(target, det)["stage3_revision"]
    assert rec["masked_columns"] == [7, 8]


def test_white_fit_sampler_must_match_the_settings():
    s = {"nwalkers": 50, "nsteps": 12000, "nburn": 2000}
    compare.check_white_sampler(s, {"mirimage": dict(s, seed=1234)}, "mirimage")
    for record in ({"mirimage": dict(s, nsteps=6000, seed=1234)}, dict(s, nsteps=6000, seed=1234), None):
        with pytest.raises(ValueError, match="white"):
            compare.check_white_sampler(s, record, "mirimage")


def fake_target(monkeypatch, topdir, s: dict) -> None:
    """Point reduce and white_fit at one detector "nrs1" of a test target whose products are in topdir."""
    for module in (reduce, white_fit):
        monkeypatch.setattr(module, "topdir_of", lambda _t: topdir)
        monkeypatch.setattr(module, "detectors", lambda _t: ["nrs1"])
        monkeypatch.setattr(module, "load_settings", lambda _t, _det: s)


@pytest.mark.parametrize("step", ["stage5", "white_fit", "exotedrf"])
def test_a_rerun_refuses_to_mix_with_earlier_output(tmp_path, monkeypatch, step):
    """Stage 5, the white-light fit and exoTEDRF's Stages 1-3 stop before they write or delete anything."""
    fake_target(monkeypatch, tmp_path, settings([]) | {"mode": "G395H", "not_compared": ""})
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    old, run = {"stage5": (tmp_path / "nrs1" / "Stage5_sci", lambda: reduce.run_s5("Test-1b", "sci")),
                "white_fit": (tmp_path / "nrs1" / "Stage5_white", white_fit.main),
                "exotedrf": (tmp_path / "exotedrf", lambda: soss_stage123.run_visit(
                    "Test-1b", {"defaults": {"SOSS": {}}, "Test-1b": {"mode": "SOSS", "uncal_dir": "uncal"}},
                    tmp_path, sys.executable))}[step]
    old.mkdir(parents=True)
    (old / "earlier").write_text("earlier")
    before = sorted(tmp_path.rglob("*"))
    monkeypatch.setattr("sys.argv", ["white_fit.py", "Test-1b"])
    with pytest.raises(FileExistsError, match="would mix with this run's"):
        run()
    assert sorted(tmp_path.rglob("*")) == before  # orbit.json and the earlier output stand


@pytest.mark.parametrize(("case", "message"), [("complete", None), ("chunk_fails", r"chunks \[1\] failed"),
                                               ("channel_missing", "2 fitted channels, expected 3")])
def test_stage5_refuses_a_failed_chunk_or_a_missing_channel(tmp_path, monkeypatch, case, message):
    """Every chunk must exit 0 and every bin must have its fit; with both, the fakes reach the stage log."""
    fake_target(monkeypatch, tmp_path, settings([]) | {"not_compared": ""})
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {"nrs1": {"steps": []}}}))
    (tmp_path / "logs").mkdir()
    (tmp_path / "nrs1").mkdir()
    np.savetxt(tmp_path / "nrs1" / "bins_sci.txt", [[3.0, 3.02], [3.02, 3.04], [3.04, 3.06]])
    monkeypatch.setattr(reduce, "channel_fit", lambda *_a: {})
    monkeypatch.setattr(reduce, "render_s5", lambda *_a: tmp_path / "ecf")

    class Chunk:  # chunk k (its seed is 1000 + k) fits channel k, as three channels deal over three chunks
        def __init__(self, args, **_kw):
            self.k = int(args[-1].split()[-1]) - 1000
            if not (case == "channel_missing" and self.k == 1):
                run = tmp_path / "nrs1" / "Stage5_sci" / f"chunk{self.k:02d}" / "S5_test" / "ap4_bg8"
                run.mkdir(parents=True)
                (run / f"S5_emcee_fitparams_ch{self.k:02d}.csv").write_text("fit")

        def wait(self) -> int:
            return int(case == "chunk_fails" and self.k == 1)

    monkeypatch.setattr(reduce.subprocess, "Popen", Chunk)
    if message is None:
        reduce.run_s5("Test-1b", "sci")
        assert json.loads((tmp_path / "stage_log.jsonl").read_text())["stage"] == 5
    else:
        with pytest.raises(RuntimeError, match=message):
            reduce.run_s5("Test-1b", "sci")
        assert not (tmp_path / "stage_log.jsonl").exists()
