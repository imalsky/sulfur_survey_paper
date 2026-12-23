"""Stage 5 control files of the white-light and channel fits, and the partial-transit fit."""

from types import SimpleNamespace

import h5py
import numpy as np
import pandas as pd
import pytest
import reduce
import white_fit
import xarray as xr
from driver_helpers import EVENT, LISTED, N_INT, N_REMOVED, NO_BASELINE_TERMS, settings, stage4
from eureka.lib.readECF import MetaClass
from eureka.lib.readEPF import Parameters
from eureka.lib.util import manual_clip
from eureka.S5_lightcurve_fitting.models import StepModel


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
    assert "$" not in epf
    assert "$" not in ecf
    assert eureka_fits_white(ecf_dir)
    # Eureka!'s StepModel applies the step where time - time[0] >= steptime: that must start at the event.
    steptime = float(next(line.split()[1] for line in epf.splitlines() if line.startswith("steptime0")))
    assert int(np.argmax(time - time[0] >= steptime)) == EVENT
    assert f"manual_clip     [[{EVENT}, {EVENT + N_REMOVED}]]" in ecf
    assert "skip_channels [0, 1]" in ecf
    assert "run_nsteps          3000" in ecf
    assert "[batman_tr,polynomial,step]" in ecf

    orbit = {
        "detectors": {
            "nrs1": {
                "time_offset": 60000.0,
                "t0_bmjd": 60000.17,
                "a_rs": 11.4,
                "inc": 87.8,
                "rp": 0.146,
                "steps": [step],
                "baseline": dict(NO_BASELINE_TERMS),
            }
        }
    }
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "sci/chunk00", [1], reduce.channel_fit(s, orbit), [step])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert ptypes(epf) == {"t0": "'fixed'", "inc": "'fixed'", "a": "'fixed'", "rp": "'free'"}
    assert not eureka_fits_white(ecf_dir)  # a channel fit must not take a white-light prior
    assert f"steptime0    {steptime:.8f}   'fixed'" in epf
    assert "step0        -3.000000e-03   'free'" in epf
    assert "a            11.4" in epf
    assert "inc          87.8" in epf
    assert "run_nburn           1000" in ecf
    assert f"manual_clip     [[{EVENT}, {EVENT + N_REMOVED}]]" in ecf
    assert "nrs1/Stage5_sci/chunk00/" in ecf

    ecf_dir = reduce.render_s5(
        dict(s, tilt_events=[]), tmp_path, "sci", "sci/chunk01", [1], reduce.channel_fit(s, orbit), []
    )
    assert "step0" not in (ecf_dir / "S5_fit_par.epf").read_text()
    assert "manual_clip     None" in (ecf_dir / "S5_test_nrs1.ecf").read_text()

    # a listed ramp: in the channels r1 is free inside 5-100/day from its white-light median, as r0 is; a start
    # trim of 10 integrations' worth of time, a paper's removed integrations and one spot window are all removed
    ramped = dict(s, ramp=True, ramp_source="test")
    orbit["detectors"]["nrs1"]["baseline"] = NO_BASELINE_TERMS | {
        "ramp": True,
        "source": "test",
        "r0": 1e-3,
        "r1": 42.0,
    }
    window = {"start_bmjd": time[100], "end_bmjd": time[119], "source": "test"}
    removed = [{"first_integration": 200, "n_removed": 15, "source": "test"}]
    plain = dict(
        ramped,
        tilt_events=[],
        start_trim_s=10 * 0.00074 * reduce.SECONDS_PER_DAY,
        spot_windows=[window],
        removed_integrations=removed,
    )
    ecf_dir = reduce.render_s5(plain, tmp_path, "sci", "sci/chunk02", [1], reduce.channel_fit(ramped, orbit), [])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert "r1           4.200000e+01   'free'   5.0   100.0   U" in epf
    assert "r0           0.0001   'free'   -0.05   0.05   U" in epf
    # the removed integrations add no step to the model
    assert "[batman_tr,polynomial,expramp]" in ecf
    assert "ypos" not in epf
    miri = dict(plain, noise_gp=True, trace_terms=True)
    miri_dir = reduce.render_s5(miri, tmp_path, "sci", "sci/chunk03", [1], reduce.channel_fit(ramped, orbit), [])
    assert "[batman_tr,polynomial,expramp,ypos,ywidth,GP]" in (miri_dir / "S5_test_nrs1.ecf").read_text()
    lines = [line.split() for line in (miri_dir / "S5_fit_par.epf").read_text().splitlines()]
    assert ["ypos", "0.0", "'free'", "0.0", "0.1", "N"] in lines
    assert ["ywidth", "0.0", "'free'", "0.0", "0.1", "N"] in lines
    assert ["A", "-15", "'free'", "-22", "-8", "U"] in lines
    assert ["m", "-1", "'free'", "-8", "0", "U"] in lines
    assert "manual_clip     [[0, 10], [200, 215], [100, 120]]" in ecf
    with pytest.raises(ValueError, match=r"targets\.toml now says False"):  # orbit.json of another ramp setting
        reduce.channel_fit(s, orbit)
    del orbit["detectors"]["nrs1"]["baseline"]["source"]
    with pytest.raises(KeyError, match="before the ramp was listed per visit"):
        reduce.channel_fit(ramped, orbit)


@pytest.mark.parametrize(
    ("trim_integrations", "removed", "first_kept"),
    [(0, [], 0), (10, [], 10), (10, [{"first_integration": 10, "n_removed": 10, "source": "t"}], 20)],
)
def test_a_tilt_step_falls_on_its_integration_after_the_start_trim(tmp_path, trim_integrations, removed, first_kept):
    """Through Eureka!'s own clip and step model, the step starts at the first kept integration after the event.

    Eureka! removes the clipped integrations and counts the step time from the first one kept, which a removed
    range that meets the start trim moves on.
    """
    time = 60000.0 + np.arange(N_INT) * 0.00074
    stage4(tmp_path, "nrs1", "sci", time, np.ones(N_INT))
    s = dict(
        settings(LISTED),
        start_trim_s=(trim_integrations - 0.5) * 0.00074 * reduce.SECONDS_PER_DAY,
        removed_integrations=removed,
    )
    fit = {
        "orbit_ptype": "'fixed'",
        "time_offset": 60000.0,
        "t0_rel": 0.17,
        "t0_lo": 0,
        "t0_hi": 10,
        "inc_value": 87.0,
        "inc_lo": 0,
        "inc_hi": 90,
        "a_value": 11.0,
        "a_lo": 1,
        "a_hi": 100,
        "rp_start": 0.1,
        "rp_ptype": "'free'",
        "ramp": None,
    }
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [-0.003])
    meta = MetaClass(str(ecf_dir), "S5_test_nrs1.ecf")
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    _, lc, _ = manual_clip(xr.Dataset({"data": ("time", np.ones(N_INT))}, coords={"time": time}), meta, log)
    model = StepModel(parameters=Parameters(str(ecf_dir), "S5_fit_par.epf"), time=lc.time.values).eval()
    kept = np.flatnonzero(np.isin(time, lc.time.values))
    assert kept[0] == first_kept
    assert kept[int(np.argmax(model != 1.0))] == EVENT + N_REMOVED  # the first kept integration after the event
    with pytest.raises(ValueError, match="before the first kept integration"):
        reduce.render_s5(
            dict(s, start_trim_s=(EVENT + 0.5) * 0.00074 * reduce.SECONDS_PER_DAY),
            tmp_path,
            "sci",
            "white",
            [0],
            fit,
            [-0.003],
        )
    past_end = [{"first_integration": N_INT - 5, "n_removed": 10, "source": "t"}]
    with pytest.raises(ValueError, match="run past the light curve"):
        reduce.render_s5(dict(s, removed_integrations=past_end), tmp_path, "sci", "white", [0], fit, [-0.003])


def test_an_integration_with_a_near_zero_error_is_removed(tmp_path):
    """One integration whose error collapses in a channel is removed from the fit of every grid.

    The collapse is a whole-frame jump leaving one group; more than MAX_LOW_ERROR_INTEGRATIONS of them is refused.
    """
    time = 60000.0 + np.arange(N_INT) * 0.00074
    stage4(tmp_path, "nrs1", "sci", time, np.ones(N_INT))
    stage4(tmp_path, "nrs1", "pub", time, np.ones(N_INT))
    pub = next((tmp_path / "nrs1" / "Stage4_pub").rglob("S4_test_LCData.h5"))
    with h5py.File(pub, "r+") as f:
        err, mask = f["err"][:], f["mask"][:]
        err[1, 7] = 1e-7
        err[0, 20:24], mask[0, 20:24] = 0.0, 1  # points Eureka! masked: not broken fits, not removed
        f["err"][...], f["mask"][...] = err, mask
    fit = {
        "orbit_ptype": "'fixed'",
        "time_offset": 60000.0,
        "t0_rel": 0.17,
        "t0_lo": 0,
        "t0_hi": 10,
        "inc_value": 87.0,
        "inc_lo": 0,
        "inc_hi": 90,
        "a_value": 11.0,
        "a_lo": 1,
        "a_hi": 100,
        "rp_start": 0.1,
        "rp_ptype": "'free'",
        "ramp": None,
    }
    s = dict(settings([]), removed_integrations=[])
    ecf = (reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, []) / "S5_test_nrs1.ecf").read_text()
    assert "manual_clip     [[7, 8]]" in ecf
    with h5py.File(pub, "r+") as f:
        err[1, 10:14] = 1e-7
        f["err"][...] = err
    with pytest.raises(ValueError, match="look at their ramps"):
        reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [])


def eureka_fits_white(ecf_dir) -> bool:
    """Whether Eureka! 1.4 runs the white-light fit on these control files: s5_fit.py's own test (meta.whitep)."""
    params = Parameters(str(ecf_dir), "S5_fit_par.epf")
    return any("white_free" in v or "white_fixed" in v for v in params.dict.values())


def ptypes(epf: str) -> dict:
    rows = [line.split() for line in epf.splitlines() if line and not line.startswith("#")]
    return {r[0]: r[2] for r in rows if r[0] in ("t0", "inc", "a", "rp")}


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
    assert "a            11.0" in epf
    assert "inc          87.0" in epf
    with pytest.raises(ValueError, match="needs fixed_orbit"):
        white_fit.white_start(dict(s, fixed_orbit=False), tmp_path)
    with pytest.raises(ValueError, match="neither contact"):
        white_fit.white_start(dict(s, t0_start_bjd=s["t0_bjd"] + 0.2), tmp_path)

    # Eureka! lists free parameters only: the orbit of the result is the one held, and no bound is checked on it
    run = tmp_path / "nrs1" / "Stage5_white" / "S5_x" / "ap4_bg8"
    run.mkdir(parents=True)
    pd.DataFrame(
        {
            "Parameter": ["rp", "c0", "scatter_mult"],
            "16th": [0.099, 1.0, 1.0],
            "50th": [0.1, 1.0, 1.1],
            "84th": [0.101, 1.0, 1.2],
        }
    ).to_csv(run / "S5_emcee_fitparams_white.csv", index=False)
    monkeypatch.setattr(
        white_fit, "chain_over_tau", lambda *_: reduce.ChainLength(40.0, "rp", 40.0, "c0", {"rp": 40.0, "c0": 40.0})
    )
    out, _ = white_fit.read_white(s, tmp_path, fit, "white")
    assert (out["a_rs"], out["inc"], out["t0_bjd_tdb"]) == (11.0, 87.0, pytest.approx(s["t0_bjd"]))
    white_fit.check_white(s, fit, out)

    # the manifest takes the visit as a partial transit only with fixed_orbit
    mast = tmp_path / "mast.csv"
    pd.DataFrame(
        [{"obs_id": "jw01234-o001_t1_nirspec_g395h", "filters": "F290LP;G395H", "t_min": time[0], "t_max": time[-1]}]
    ).to_csv(mast, index=False)
    target = {
        "planet": "Test-1b",
        "program": "1234",
        "obs": 1,
        "mode": "G395H",
        "period": s["period"],
        "t0_bjd": s["t0_bjd"],
        "t14_h": s["t14_h"],
        "fixed_orbit": True,
        "nrs1": {},
    }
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
