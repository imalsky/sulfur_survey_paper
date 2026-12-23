"""The pass bar of compare.py and the checks that refuse fits it cannot judge."""

import json
import os

import compare
import numpy as np
import pandas as pd
import pytest
import reduce
from driver_helpers import KEPT, NO_BASELINE_TERMS, REVISION, fake_stage5, settings, write_chain


def bar(tmp_path) -> dict:
    """Return the pass bar of the fake sampled fits on the published bins."""
    fits = compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)
    return compare.group_bar(fits, "nrs1", str(tmp_path / "pub.csv"), [])


@pytest.mark.parametrize(
    ("offset_ppm", "scatter_sigma", "error_scale", "passes"),
    [(300.0, 0.3, 1.0, True), (300.0, 0.3, 1.5, False), (0.0, 2.0, 1.0, False)],
)
def test_pass_bar(tmp_path, offset_ppm, scatter_sigma, error_scale, passes):
    """One constant offset is free; scatter beyond the errors or errors 1.5 times the published ones fail."""
    rng = np.random.default_rng(4)
    n = 60
    lo = 3.0 + 0.02 * np.arange(n)
    hi = lo + 0.02
    rp_pub, err_pub = np.full(n, 0.1), np.full(n, 2e-4)
    pub = pd.DataFrame(
        {"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err_pub, "rp/rs_err_hih": err_pub}
    )
    pub.to_csv(tmp_path / "pub.csv")
    depth = rp_pub**2 + offset_ppm / compare.PPM + scatter_sigma * 2 * rp_pub * err_pub * rng.standard_normal(n)
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.sqrt(depth), error_scale * err_pub, lo, hi, rng)
    g = bar(tmp_path)
    assert g["pass"] is passes
    assert g["offset_ppm"] == pytest.approx(offset_ppm, abs=10.0)
    assert g["median_error_ratio_ours_over_published"] == pytest.approx(
        error_scale, rel=0.03
    )  # our Rp/R* holds the offset


def alternate(n: int, size: float) -> np.ndarray:
    """+size, -size, ... : a pattern with no offset and no slope."""
    return size * np.where(np.arange(n) % 2 == 0, 1.0, -1.0)


def bar_on_pattern(tmp_path, resid_sigma, err_low=2e-4, err_high=2e-4, ours_err=2e-4) -> dict:
    """Bar of fits that differ from a flat published spectrum by resid_sigma, in the bar's error of a bin."""
    n = resid_sigma.size
    lo = 3.0 + 0.02 * np.arange(n)
    pd.DataFrame(
        {
            "wave_low": lo,
            "wave_hig": lo + 0.02,
            "rp/rs": np.full(n, 0.1),
            "rp/rs_err_low": np.full(n, err_low),
            "rp/rs_err_hih": np.full(n, err_high),
        }
    ).to_csv(tmp_path / "pub.csv")
    sigma = 2 * 0.1 * np.hypot(ours_err, 0.5 * (err_low + err_high))  # depth errors, in quadrature
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(
        tmp_path,
        "pub",
        np.sqrt(0.01 + resid_sigma * sigma),
        np.full(n, ours_err),
        lo,
        lo + 0.02,
        np.random.default_rng(4),
    )
    return bar(tmp_path)


@pytest.mark.parametrize(
    ("case", "failing"),
    [
        ("median", "median_abs_resid_below_0.5"),
        ("outliers", "fraction_beyond_2sigma_below_0.05"),
        ("small_errors", "error_ratio_in_0.7_1.4"),
        ("asymmetric_published", None),
    ],
)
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
    pd.DataFrame(
        {"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err_pub, "rp/rs_err_hih": err_pub}
    ).to_csv(tmp_path / "pub.csv")
    wave = 0.5 * (lo + hi)
    depth = (
        rp_pub**2
        + slope_ppm_per_um / compare.PPM * (wave - wave.mean())
        + scatter_sigma * 2 * rp_pub * 2e-4 * rng.standard_normal(n)
    )
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.sqrt(depth), np.full(n, 2e-4), lo, hi, rng)
    return wave, depth - rp_pub**2


@pytest.mark.parametrize(("slope_ppm_per_um", "passes"), [(0.0, True), (30.0, False), (-30.0, False)])
def test_pass_bar_slope(tmp_path, slope_ppm_per_um, passes):
    """A slope of the difference of either sign fails the bar when the other three checks see nothing."""
    wave, diff = slope_case(tmp_path, 60, slope_ppm_per_um, 0.3)
    g = bar(tmp_path)
    assert g["pass"] is passes
    assert g["checks"]["slope_within_3_scaled_errors"] is passes
    assert all(ok for name, ok in g["checks"].items() if name != "slope_within_3_scaled_errors")
    # numpy's own scaled covariance with equal weights; the bar's weights differ by under 1e-3 (our depth error
    # follows Rp/R*), and one degree of freedom fewer would change the error by 9e-3
    coef, cov = np.polyfit(wave, diff, 1, cov=True)
    assert g["slope_ppm_per_um"] == pytest.approx(coef[0] * compare.PPM, abs=0.02)
    assert g["slope_err_scaled_ppm_per_um"] == pytest.approx(np.sqrt(cov[0, 0]) * compare.PPM, rel=2e-3)
    assert g["slope_err_scaled_ppm_per_um"] < 0.5 * g["slope_err_ppm_per_um"]


@pytest.mark.parametrize(
    ("n", "scatter_sigma", "err_pub", "message"),
    [
        (3, 0.3, 2e-4, "slope check needs"),
        (60, 0.0, 2e-4, "exact straight line"),
        (60, 0.3, 0.0, "not finite and positive"),
        (60, 0.3, np.inf, "not finite and positive"),
    ],
)
def test_pass_bar_refuses_what_it_cannot_judge(tmp_path, n, scatter_sigma, err_pub, message):
    """Too few bins, a difference with no scatter and an error that is zero or infinite are refused."""
    slope_case(tmp_path, n, 0.0, scatter_sigma, err_pub)
    with pytest.raises(ValueError, match=message):
        bar(tmp_path)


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
        pd.concat([t, pd.DataFrame({"Parameter": ["r1"], "16th": [r1 - 1], "50th": [r1], "84th": [r1 + 0.4]})]).to_csv(
            f, index=False
        )
    with pytest.raises(ValueError, match=r"channel 1: ramp rate r1 99\.50 per day sits at its prior bound"):
        compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)


@pytest.mark.parametrize(
    ("case", "message"),
    [
        ("channel_missing", r"fitted channels \[0, 1, 3, 4, 5\] do not match 6 bins"),
        ("published_bin_missing", r"our bin 3\.04-3\.06 um matches 0 published bins"),
        ("published_bin_twice", r"our bin 3\.04-3\.06 um matches 2 published bins"),
    ],
)
def test_compare_refuses_fits_that_do_not_match_the_bins(tmp_path, case, message):
    """A bin without its channel fit, or a bin that is not exactly one published bin, stops the bar."""
    n = 6
    lo = np.round(3.0 + 0.02 * np.arange(n), 6)
    (tmp_path / "nrs1").mkdir()
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    fake_stage5(tmp_path, "pub", np.full(n, 0.1), np.full(n, 2e-4), lo, lo + 0.02, np.random.default_rng(8))
    pub = pd.DataFrame(
        {
            "wave_low": lo,
            "wave_hig": lo + 0.02,
            "rp/rs": np.full(n, 0.1),
            "rp/rs_err_low": np.full(n, 2e-4),
            "rp/rs_err_hih": np.full(n, 2e-4),
        }
    )
    if case == "channel_missing":
        next((tmp_path / "nrs1" / "Stage5_pub").rglob("S5_emcee_fitparams_ch02.csv")).unlink()
    elif case == "published_bin_missing":
        pub = pub.drop(index=2)
    else:
        pub = pd.concat([pub, pub.iloc[[2]]])
    pub.to_csv(tmp_path / "pub.csv")
    with pytest.raises(ValueError, match=message):
        bar(tmp_path)


def test_a_detector_not_compared_is_written_and_listed_but_not_judged(tmp_path, monkeypatch):
    """TOI-1130b SOSS order 2: its spectrum is written, with no published grid or pass bar, and listed."""
    reason = "one published bin in the fit band"
    settings_of = {
        det: {
            "target": "T",
            "detector": det,
            "ramp": False,
            "noise_gp": False,
            "trace_terms": False,
            "start_trim_s": 0,
            "mode": "SOSS",
            "nwalkers": 50,
            "nsteps": 3000,
            "white_nsteps": 0,
            "nburn": 1000,
            "pub_file": str(tmp_path / det),
            "pub_label": "test",
            "fit_band_um": [],
            "not_compared": reason if det == "order2" else "",
        }
        for det in ("order1", "order2")
    }
    wave = np.linspace(1.0, 2.0, 10)
    judged, compared, sampled = [], [], []

    def group_bar(_fits, det, *_a):
        judged.append(det)
        printed = (
            "n_bins",
            "offset_ppm",
            "median_abs_resid_sigma",
            "fraction_beyond_2sigma",
            "median_error_ratio_ours_over_published",
            "slope_ppm_per_um",
            "slope_err_scaled_ppm_per_um",
            "slope_over_scaled_err",
        )
        return dict.fromkeys(printed, 0.0) | {
            "pass": True,
            "checks": {},
            "_plot": (wave,) * 6,
            "_fits": None,
            "published_bins_not_compared_um": [],
        }

    fitted = dict.fromkeys(("t0_bjd_tdb", "a_rs", "inc", "rp", "scatter_mult", "steps"), 0.0)
    orbit = {det: fitted | {"baseline": NO_BASELINE_TERMS} for det in settings_of}
    sampler = {det: {"nwalkers": 50, "nsteps": 3000, "nburn": 1000, "seed": 1234} for det in settings_of}
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": orbit, "sampler": sampler}))
    monkeypatch.setattr(compare, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(compare, "detectors", lambda _t: sorted(settings_of))
    monkeypatch.setattr(compare, "revision_of", lambda _t: REVISION)
    monkeypatch.setattr(
        compare, "stage3_revision", lambda _topdir, _dets, cmp, revision: compared.extend(cmp) or revision
    )
    monkeypatch.setattr(compare, "load_settings", lambda _t, det: settings_of[det])
    fits = pd.DataFrame({"ch": [0, 1], "rp": 0.1, "err_lo": 1e-4, "err_hi": 1e-4})
    fits = fits.assign(wave_low=[1.0, 1.1], wave_hig=[1.1, 1.2])
    monkeypatch.setattr(compare, "fitted_rp", lambda _topdir, det, variant, *_a: sampled.append((det, variant)) or fits)
    monkeypatch.setattr(compare, "fit_channels", lambda *_a: fits)
    monkeypatch.setattr(compare, "chain_report", lambda _f: {})
    monkeypatch.setattr(compare, "write_science", lambda _topdir, det, mode, _f: f"{mode}_{det}.csv")
    monkeypatch.setattr(compare, "group_bar", group_bar)
    monkeypatch.setattr("sys.argv", ["compare.py", "Test-1b"])
    compare.main()
    out = json.loads((tmp_path / "compare.json").read_text())
    assert judged == list(out["groups"]) == compared == ["order1"]
    assert sampled == [("order1", "sci"), ("order2", "sci")]  # no ramp: no sampled fit of a published bin is read
    assert out["not_compared"] == {"order2": {"reason": reason, "science_file": "SOSS_order2.csv"}}
    assert out["science_files"] == ["SOSS_order1.csv", "SOSS_order2.csv"]
    assert out["pass_all"] is True
    # a failed bar keeps its verdict on disk and exits with its own code, which the queue reads
    monkeypatch.setattr(compare, "group_bar", lambda *a: group_bar(*a) | {"pass": False})
    with pytest.raises(SystemExit) as ended:
        compare.main()
    assert ended.value.code == compare.FAILED_BAR
    assert json.loads((tmp_path / "compare.json").read_text())["pass_all"] is False
    monkeypatch.setattr(reduce, "load_settings", lambda _t, det: settings_of[det])
    monkeypatch.setattr(reduce, "render", lambda *_a: pytest.fail("a published grid was made for order 2"))
    reduce.run_stage("Test-1b", "order2", 4, "pub")  # Eureka!'s grid reader fails on one bin, so none is made
    settings_of["order1"]["not_compared"] = reason
    with pytest.raises(SystemExit, match="every detector has a not_compared reason"):
        compare.main()


@pytest.mark.parametrize("ramp", [False, True])
def test_each_grid_is_judged_on_the_fit_it_calls_for(tmp_path, monkeypatch, ramp):
    """The written spectrum is the sampled one; the published bins are sampled only with a ramp."""
    lo = 3.0 + 0.02 * np.arange(20)
    rng = np.random.default_rng(9)
    base = pd.DataFrame({"ch": range(20), "rp": 0.1, "err_lo": 2e-4, "err_hi": 2e-4, "scatter_mult": 1.0})
    base = base.assign(wave_low=lo, wave_hig=lo + 0.02)
    chains = {
        "chain_over_tau": 30.0, "slowest_gated": "rp", "ungated_chain_over_tau": 25.0, "slowest_ungated": "c0",
    }  # fmt: skip
    pub = base[["wave_low", "wave_hig"]].assign(
        **{"rp/rs": 0.1 + 2e-5 * rng.standard_normal(20), "rp/rs_err_low": 2e-4, "rp/rs_err_hih": 2e-4}
    )
    pub.to_csv(tmp_path / "pub.csv")
    s = settings([]) | {
        "ramp": ramp, "mode": "G395H", "nwalkers": 50, "nsteps": 3000, "white_nsteps": 0, "nburn": 1000,
        "pub_file": str(tmp_path / "pub.csv"), "pub_label": "test", "fit_band_um": [3.0, 3.2], "not_compared": "", "pass_bar_excluded_um": [[3.2, 3.4]],
        "masked_wavelengths_um": [[3.2, 3.4]],
    }  # fmt: skip
    # 1000 ppm apart in depth, so the offset of the bar tells which fit it was given
    offsets = {("sampled", "sci"): 0.0, ("best", "sci"): 1e-5, ("sampled", "pub"): 0.0049, ("best", "pub"): -0.0051}
    calls = []

    def fake(kind, columns):
        def fits(*args):
            variant = next(a for a in args if a in ("sci", "pub"))
            calls.append((kind, variant))
            return base.assign(rp=0.1 + offsets[kind, variant], **columns)

        return fits

    fitted = {"t0_bjd_tdb": 0.0, "a_rs": 11.0, "inc": 87.0, "rp": 0.1, "scatter_mult": 1.0, "steps": []}
    baseline = NO_BASELINE_TERMS | {"ramp": ramp, "source": "paper", "r1": 30.0}
    sampler = {"nrs1": {"nwalkers": 50, "nsteps": 3000, "nburn": 1000, "seed": 1234}}
    orbit = {"detectors": {"nrs1": fitted | {"baseline": baseline}}, "sampler": sampler}
    (tmp_path / "orbit.json").write_text(json.dumps(orbit))
    monkeypatch.setattr(compare, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(compare, "detectors", lambda _t: ["nrs1"])
    monkeypatch.setattr(compare, "revision_of", lambda _t: REVISION)
    monkeypatch.setattr(compare, "stage3_revision", lambda *_a: REVISION)
    monkeypatch.setattr(compare, "load_settings", lambda *_a: s)
    monkeypatch.setattr(compare, "fitted_rp", fake("sampled", chains))
    monkeypatch.setattr(compare, "fit_channels", fake("best", {}))
    monkeypatch.setattr(compare, "chain_report", lambda f: {"channels_reported": len(f)})
    monkeypatch.setattr("sys.argv", ["compare.py", "Test-1b"])
    compare.main()
    out = json.loads((tmp_path / "compare.json").read_text())
    group = out["groups"]["nrs1"]
    written = pd.read_csv(tmp_path / "spectrum" / "G395H_NRS1_R100.csv")
    assert (written["rp/rs"] == 0.1).all()
    assert group["n_bins"] == 10
    if ramp:
        assert calls == [("sampled", "sci"), ("sampled", "pub")]
        assert group["published_bins_fit"] == "sampled"
        assert group["channels_reported"] == 10  # the bins inside the fit band alone
        assert group["offset_ppm"] == pytest.approx(1004, abs=5)
    else:
        assert calls == [("sampled", "sci"), ("best", "sci"), ("best", "pub")]
        assert group["published_bins_fit"] == "least squares"
        assert group["offset_ppm"] == pytest.approx(-994, abs=5)
        assert out["science_against_least_squares"]["nrs1"]["largest_shift_sigma"] == pytest.approx(0.05)
        offsets["best", "sci"] = 1e-4  # half an error: the sampled spectrum is refused, and nothing is written
        written_before = (tmp_path / "spectrum" / "G395H_NRS1_R100.csv").stat().st_mtime_ns
        with pytest.raises(ValueError, match="differ from the least-squares fits"):
            compare.main()
        assert (tmp_path / "spectrum" / "G395H_NRS1_R100.csv").stat().st_mtime_ns == written_before


def test_compare_refuses_a_negative_published_error(tmp_path):
    """A signed lower error would shrink the summed error; it is refused, not summed."""
    slope_case(tmp_path, 60, 0.0, 0.3, 2e-4)
    pub = pd.read_csv(tmp_path / "pub.csv", index_col=0)
    pub["rp/rs_err_low"] *= -1
    pub.to_csv(tmp_path / "pub.csv")
    with pytest.raises(ValueError, match="negative values"):
        bar(tmp_path)


def test_white_fit_sampler_must_match_the_settings():
    s = {"nwalkers": 50, "nsteps": 12000, "white_nsteps": 0, "nburn": 2000}
    compare.check_white_sampler(s, {"mirimage": dict(s, seed=1234)}, "mirimage")
    for record in ({"mirimage": dict(s, nsteps=6000, seed=1234)}, dict(s, nsteps=6000, seed=1234), None):
        with pytest.raises(ValueError, match="white"):
            compare.check_white_sampler(s, record, "mirimage")
