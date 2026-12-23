"""The shared orbit of a planet (planet_orbit.py), against transits of a known orbit."""

import json
import os

import batman
import h5py
import numpy as np
import planet_orbit as po
import pytest
from driver_helpers import NO_BASELINE_TERMS, settings

A, B, PER = 11.0, 0.45, 4.0
INC = float(np.degrees(np.arccos(B / A)))
U = np.array([0.1, 0.2])
A_RANGE = (6.6, 15.4)
N = 600


def transit(t: np.ndarray, t0: float, rp: float) -> np.ndarray:
    """Return the known orbit's transit, from batman directly."""
    q = batman.TransitParams()
    q.t0, q.per, q.a, q.inc, q.ecc, q.w = t0, PER, A, INC, 0.0, 90.0
    q.rp, q.limb_dark, q.u = rp, "quadratic", list(U)
    return batman.TransitModel(q, t).light_curve(q)


def curve(t0: float, rp: float, noise: float, rng, extra=0.0) -> po.WhiteCurve:
    """Return a noisy light curve on a slope whose own fit started 30 s and 1 % off."""
    t = np.linspace(t0 - 0.12, t0 + 0.12, N)
    flux = 3e4 * transit(t, t0, rp) * (1 + 2e-3 * (t - t0)) * (1 + noise * rng.standard_normal(N) + extra)
    terms = np.array([np.ones(N), t - t.mean()])
    return po.WhiteCurve(t, flux, np.full(N, 3e4 * noise), terms, U, PER, t0 + 30 / 86400, 1.01 * rp)


def test_one_orbit_and_each_curves_own_time_and_radius_are_recovered():
    rng = np.random.default_rng(5)
    truth = [(60000.0, 0.10), (60040.0001, 0.103), (60200.0, 0.099)]
    fit = po.fit_shared([curve(t0, rp, 1e-7, rng) for t0, rp in truth], A_RANGE, (11.5, 0.3))
    assert (fit.a, fit.b) == pytest.approx((A, B), abs=2e-3)
    assert fit.inc == pytest.approx(INC, abs=2e-2)
    np.testing.assert_allclose(fit.rp, [rp for _, rp in truth], atol=2e-6)
    np.testing.assert_allclose((fit.t0 - [t0 for t0, _ in truth]) * 86400, 0.0, atol=0.05)


def test_the_mid_transit_times_do_not_depend_on_where_the_fit_starts():
    """Starts under a second off: a step relative to so small an offset vanishes beside a date of 60000."""
    truth = 60000.0 + np.array([0.123, 40.456, 80.789, 120.321])
    found = []
    for off in (30.0, 0.5, 0.1):
        rng = np.random.default_rng(9)
        curves = [curve(t0, 0.1, 2e-4, rng) for t0 in truth]
        for c, t0 in zip(curves, truth, strict=True):
            c.t0 = t0 + off / 86400
        found.append(po.fit_shared(curves, A_RANGE, (A, B)).t0)
    np.testing.assert_allclose((np.array(found) - found[0]) * 86400, 0.0, atol=2e-3)


def test_the_errors_cover_repeated_fits_and_a_held_orbit_stays():
    rng = np.random.default_rng(6)
    fits = [po.fit_shared([curve(60000.0, 0.1, 2e-4, rng) for _ in range(2)], A_RANGE, (A, B)) for _ in range(100)]
    pulls = np.array([((f.a - A) / f.a_err, (f.b - B) / f.b_err) for f in fits])
    np.testing.assert_allclose(pulls.std(axis=0), 1.0, atol=0.25)  # 3.5 standard errors of the scatter
    held = po.fit_shared([curve(60000.0, 0.1, 2e-4, rng)], A_RANGE, (A, B), fixed=True)
    assert (held.a, held.b, held.a_err, held.b_err) == (A, B, 0.0, 0.0)


def test_slow_noise_is_measured_and_takes_weight():
    """White noise scores 1; a slow drift of the size of the noise scores above it, and its curve's errors grow so."""
    rng = np.random.default_rng(7)
    t = np.linspace(0.0, 0.24, N)
    white = rng.standard_normal(N)
    drift = np.convolve(rng.standard_normal(N + 40), np.ones(41) / np.sqrt(41), "valid")
    assert po.slow_noise(t, white) < 1.2
    assert po.slow_noise(t, white + drift) > 2.5
    quiet, slow = (curve(60000.0, 0.1, 2e-4, rng, extra=x) for x in (0.0, 2e-4 * drift))
    before = slow.w.copy()
    own = po.widen_errors(slow, A_RANGE, (A, B))
    np.testing.assert_allclose(before / slow.w, own["scatter"] * own["slow_noise"])
    assert own["slow_noise"] > 2 * po.widen_errors(quiet, A_RANGE, (A, B))["slow_noise"]
    gapped = np.concatenate([t[:300], t[300:] + 0.5])  # the same series with a gap of 12 h: no bin runs over it
    assert po.slow_noise(gapped, white + drift) == pytest.approx(po.slow_noise(t, white + drift), rel=0.05)
    with pytest.raises(ValueError, match="too few"):
        po.slow_noise(t[:5], white[:5])


def write_visit(root, name: str, dets: dict, rng) -> None:
    """Write a visit's white light curves and the orbit.json of its own fits, each off the known orbit."""
    entries = {}
    for det, (t0, rp, noise, _) in dets.items():
        t = np.linspace(t0 - 0.12, t0 + 0.12, N)
        run = root / name / det / "Stage4_sci" / "S4_test_run1" / "ap4_bg8"
        run.mkdir(parents=True)
        with h5py.File(run / "S4_test_LCData.h5", "w") as f:
            f["time"], f["err_white"] = t, np.full(N, noise)
            f["flux_white"] = transit(t, t0, rp) * (1 + noise * rng.standard_normal(N))
            f["mask_white"], f["mask"] = np.zeros(N, np.int8), np.zeros((1, N), np.int8)
            f["data"], f["err"] = np.ones((1, N)), np.full((1, N), noise)
            f["exotic-ld_quad_white"] = np.tile(U, (2, 1))
        entries[det] = {
            "t0_bmjd": t0 + 1e-4, "t0_bjd_tdb": t0 + 1e-4 + po.BJD_MINUS_BMJD, "a_rs": 10.0, "inc": 86.0,
            "rp": 0.98 * rp,
            "steps": [], "time_offset": np.floor(t0), "baseline": dict(NO_BASELINE_TERMS),
        }  # fmt: skip
    (root / name / "orbit.json").write_text(json.dumps({"detectors": entries}))


def test_every_visit_gets_the_planets_orbit(tmp_path, monkeypatch):
    """The orbit comes from the curves that may set it; order 2 and a partial transit take it; a rerun repeats it."""
    rng = np.random.default_rng(8)
    visits = {  # mid-transit, Rp/R*, noise, orbit held in the visit's own fit
        "T": {"nrs1": (60000.0, 0.1, 1e-4, False), "nrs2": (60000.0001, 0.101, 1e-4, False)},
        "T_SOSS": {"order2": (60040.0, 0.102, 1e-4, False)},
        "T_MIRI_LRS": {"mirimage": (60080.0, 0.103, 1e-4, True)},
    }
    for name, dets in visits.items():
        write_visit(tmp_path, name, dets, rng)
    monkeypatch.setattr(po, "topdir_of", lambda t: tmp_path / t)
    monkeypatch.setattr(po, "load_targets", lambda: {"defaults": {}, "T2": {}, **{v: {} for v in visits}})
    monkeypatch.setattr(po, "detectors", lambda t: sorted(visits[t]))
    monkeypatch.setattr(
        po,
        "load_settings",
        lambda t, d: settings([]) | {"target": t, "detector": d, "period": PER, "fixed_orbit": visits[t][d][3]},
    )
    monkeypatch.setattr("sys.argv", ["planet_orbit.py", "T"])
    po.main()
    first = {v: json.loads((tmp_path / v / "orbit.json").read_text()) for v in visits}
    shared = first["T"]["planet_orbit"]
    assert set(shared["set_by"]) == {"T nrs1", "T nrs2"}
    assert shared["a_rs"] == pytest.approx(A, abs=5 * shared["a_err"])
    for v, dets in visits.items():
        for d, (t0, rp, _, partial) in dets.items():
            e = first[v]["detectors"][d]
            assert (e["a_rs"], e["inc"]) == (shared["a_rs"], shared["inc"])
            assert e["own_fit"] == {
                "t0_bmjd": t0 + 1e-4, "t0_bjd_tdb": t0 + 1e-4 + po.BJD_MINUS_BMJD, "a_rs": 10.0, "inc": 86.0,
            "rp": 0.98 * rp,
            }  # fmt: skip
            # a partial transit keeps the outside mid-transit time (here 8.6 s off); the others are fitted
            assert e["t0_bmjd"] == (t0 + 1e-4 if partial else pytest.approx(t0, abs=3 / 86400))
            assert e["t0_bjd_tdb"] == e["t0_bmjd"] + po.BJD_MINUS_BMJD
            assert e["rp"] == pytest.approx(rp, rel=5e-3)
    po.main()
    again = json.loads((tmp_path / "T" / "orbit.json").read_text())
    assert again["planet_orbit"]["a_rs"] == shared["a_rs"]
    assert again["detectors"]["nrs1"]["own_fit"]["a_rs"] == 10.0
    curves = next((tmp_path / "T").rglob("S4_test_LCData.h5"))
    os.utime(curves, ((tmp_path / "T" / "orbit.json").stat().st_mtime + 10,) * 2)
    with pytest.raises(ValueError, match="older than the light curves"):
        po.main()
    os.utime(curves, (0, 0))
    (tmp_path / "T_SOSS" / "orbit.json").unlink()
    with pytest.raises(FileNotFoundError):  # a visit without its white-light fit stops the planet
        po.main()
