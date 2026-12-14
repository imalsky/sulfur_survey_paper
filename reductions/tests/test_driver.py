"""Tests of the reduction driver's own arithmetic: the tilt screen, the control files, the chain check, the bar."""
import json

import h5py
import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

import compare
import reduce
import white_fit

N_INT = 465
EVENT = 270


def stage3(topdir, det: str, width: np.ndarray) -> None:
    run = topdir / det / "Stage3" / "S3_test_run1"
    (run / "ap4_bg8").mkdir(parents=True)
    with h5py.File(run / "ap4_bg8" / "S3_test_SpecData.h5", "w") as f:
        f["centroid_sy"] = width
    (run / reduce.STAGE3_COMPLETE).write_text("test\n")


def stage4(topdir, det: str, variant: str, time: np.ndarray, flux: np.ndarray) -> None:
    run = topdir / det / f"Stage4_{variant}" / "S4_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    with h5py.File(run / "S4_test_LCData.h5", "w") as f:
        f["time"], f["flux_white"] = time, flux


def settings(events: list) -> dict:
    return {"detector": "nrs1", "label": "test_nrs1", "target": "Test-1b", "tilt_events": events, "period": 4.0,
            "nwalkers": 50, "nsteps": 3000, "nburn": 1000,
            "t0_bjd": 2460000.6, "t14_h": 2.4, "a_rs": 11.0, "inc": 87.0, "rp_rs": 0.1, "a_lo_frac": 0.6,
            "a_hi_frac": 1.4, "inc_lo": 75.0, "inc_hi": 90.0}


def test_step_sigma_scores_a_jump_and_not_a_trend():
    rng = np.random.default_rng(1)
    noise = rng.standard_normal(N_INT)
    trend = 0.05 * np.arange(N_INT)  # 20 sigma_pt over the series
    sigma = white_fit.step_sigma(trend + noise)
    assert np.isnan(sigma[:2 * white_fit.SCREEN_WINDOW]).all()
    assert np.nanmax(sigma) < 6.0
    jump = 8.0
    sigma = white_fit.step_sigma(trend + noise + jump * (np.arange(N_INT) >= EVENT))
    assert abs(int(np.nanargmax(sigma)) - EVENT) <= 2
    # A jump of J sigma_pt scores J / sqrt(5 / W), within the noise of the medians.
    assert np.nanmax(sigma) == pytest.approx(jump / np.sqrt(5.0 / white_fit.SCREEN_WINDOW), rel=0.2)


def test_tilt_screen_stops_on_an_unlisted_step_only(tmp_path):
    rng = np.random.default_rng(2)
    stage3(tmp_path, "nrs1", rng.standard_normal(N_INT) + 10.0 * (np.arange(N_INT) >= EVENT))
    with pytest.raises(ValueError, match="lists no tilt event"):
        white_fit.tilt_screen(tmp_path, "nrs1", [])
    found = white_fit.tilt_screen(tmp_path, "nrs1", [{"integration": EVENT, "source": "test"}])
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
    assert white_fit.residual_screen(str(tmp_path / "clean"), "nrs1")["largest_sigma"] < 6.0
    with pytest.raises(ValueError, match="white-light residuals step"):
        white_fit.residual_screen(str(tmp_path / "stepped"), "nrs1")


def test_control_files_of_the_white_and_channel_fits(tmp_path):
    time = 60000.0 + np.arange(N_INT) * 0.00074
    step = -0.003
    stage4(tmp_path, "nrs1", "sci", time, 1e6 * (1.0 + step * (np.arange(N_INT) >= EVENT)))
    s = settings([{"integration": EVENT, "source": "test"}])
    fit, sizes = white_fit.white_start(s, tmp_path)
    assert sizes == pytest.approx([step], rel=1e-6)
    assert fit["t0_lo"] < fit["t0_rel"] < fit["t0_hi"]
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0, 1], fit, sizes)
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert ptypes(epf) == {"t0": "'white_fixed'", "inc": "'white_fixed'", "a": "'white_fixed'", "rp": "'free'"}
    assert "$" not in epf and "$" not in ecf
    assert f"steptime0    {time[EVENT] - time[0]:.8f}   'fixed'" in epf
    assert f"manual_clip     [[{EVENT}, {EVENT + 1}]]" in ecf and "skip_channels [0, 1]" in ecf
    assert "run_nsteps          3000" in ecf and "[batman_tr,polynomial,step]" in ecf

    orbit = {"detectors": {"nrs1": {"time_offset": 60000.0, "t0_bmjd": 60000.17, "a_rs": 11.4, "inc": 87.8,
                                    "rp": 0.146, "steps": [step]}}}
    ecf_dir = reduce.render_s5(dict(s, tilt_events=[]), tmp_path, "sci", "sci/chunk00", [1],
                               reduce.channel_fit(s, orbit), [])
    epf = (ecf_dir / "S5_fit_par.epf").read_text()
    ecf = (ecf_dir / "S5_test_nrs1.ecf").read_text()
    assert ptypes(epf) == {"t0": "'fixed'", "inc": "'fixed'", "a": "'fixed'", "rp": "'free'"}
    assert "step0" not in epf
    assert "a            11.4" in epf and "inc          87.8" in epf and "run_nburn           1000" in ecf
    assert "manual_clip     None" in ecf and "nrs1/Stage5_sci/chunk00/" in ecf


def ptypes(epf: str) -> dict:
    rows = [line.split() for line in epf.splitlines() if line and not line.startswith("#")]
    return {r[0]: r[2] for r in rows if r[0] in ("t0", "inc", "a", "rp")}


def write_chain(path, flat: np.ndarray, names: list) -> None:
    with h5py.File(path, "w") as f:
        f["sample"] = np.arange(flat.shape[0])
        for k, name in enumerate(names):
            f[name] = flat[:, k]


def test_chain_over_tau_of_a_known_chain(tmp_path):
    rng = np.random.default_rng(3)
    phi, nsteps, nwalkers = 0.9, 4000, 50  # AR(1): integrated autocorrelation time (1 + phi) / (1 - phi) = 19
    x = np.zeros((nsteps, nwalkers, 2))
    for i in range(1, nsteps):
        x[i] = phi * x[i - 1] + rng.standard_normal((nwalkers, 2))
    x[:, :, 1] = rng.standard_normal((nsteps, nwalkers))  # the slower parameter sets the result
    write_chain(tmp_path / "c.h5", x.reshape(-1, 2), ["slow", "fast"])
    assert reduce.chain_over_tau(str(tmp_path / "c.h5"), nwalkers) == pytest.approx(nsteps / 19.0, rel=0.15)
    with pytest.raises(ValueError, match="not a multiple"):
        reduce.chain_over_tau(str(tmp_path / "c.h5"), 7)


def test_constant_r_bins():
    lo, hi = reduce.bin_edges("R100:2.88:5.17")
    assert np.allclose(0.5 * (lo + hi) / (hi - lo), 100.0)
    assert lo[0] == 2.88 and hi[-1] <= 5.17 < hi[-1] * reduce.CONSTANT_R_RATIO
    assert np.allclose(lo[1:], hi[:-1])


def fake_stage5(topdir, variant: str, rp: np.ndarray, err: np.ndarray, lo: np.ndarray, hi: np.ndarray, rng) -> None:
    np.savetxt(topdir / "nrs1" / f"bins_{variant}.txt", np.column_stack([lo, hi]), fmt="%.6f")
    run = topdir / "nrs1" / f"Stage5_{variant}" / "chunk00" / "S5_test_run1" / "ap4_bg8"
    run.mkdir(parents=True)
    for ch in range(rp.size):
        pd.DataFrame({"Parameter": ["rp", "scatter_mult"], "16th": [rp[ch] - err[ch], 0.9],
                      "50th": [rp[ch], 1.0], "84th": [rp[ch] + err[ch], 1.1]}
                     ).to_csv(run / f"S5_emcee_fitparams_ch{ch:02d}.csv", index=False)
        write_chain(run / f"S5_emcee_samples_ch{ch:02d}.h5", rng.standard_normal((200 * 50, 1)), ["rp"])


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
    g = compare.group_bar(tmp_path, "nrs1", str(tmp_path / "pub.csv"), 50)
    assert g["pass"] is passes
    assert g["offset_ppm"] == pytest.approx(offset_ppm, abs=10.0)
    assert g["median_error_ratio_ours_over_published"] == pytest.approx(error_scale, rel=0.03)  # our Rp/R* holds the offset
