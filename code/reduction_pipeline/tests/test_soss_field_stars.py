"""Tests of the neighbouring stars' light on a SOSS frame, on synthetic traces with a known star."""

from pathlib import Path

import numpy as np
import pytest
import reduce
import soss_field_stars as stars_model
import soss_stage123
from astropy.io import fits

HOST_TEFF = 5500
PREDICTED = (-944.8, -46.0)
# Traces as cubics through rounded points of the real ones (column, row), and linear wavelengths (um).
ROWS = [np.polyfit(*zip(*points, strict=True), 3) for points in (
    [(0, 85.5), (800, 53.5), (1450, 39.3), (2047, 75.8)],
    [(0, 103.0), (600, 95.5), (1200, 116.0), (1800, 248.0)],
    [(0, 145.0), (400, 156.6), (800, 187.7), (1200, 252.7)],
)]  # fmt: skip
WAVES = [(-0.967e-3, 2.83), (-0.46e-3, 1.41), (-0.32e-3, 0.961)]
PEAK = (1.0, 0.25, 0.05)  # throughput of each order


def through(order: int, wave: np.ndarray) -> np.ndarray:
    """Return a smooth throughput, zero below 0.5 um as in the CRDS trace file."""
    return PEAK[order] * np.exp(-0.5 * ((wave - 1.3) / 0.7) ** 2) * np.clip((wave - 0.5) / 0.1, 0, 1)


def scene(teff: float, scale: float, dx: float, dy: float, width: float = 6.0) -> np.ndarray:
    """Draw a star's three orders at an offset, straight from the formulas: no part of the module's image code."""
    x, row = np.arange(2048) - dx, np.arange(256)[:, None]
    image = np.zeros((256, 2048))
    for order in range(3):
        wave = np.polyval(WAVES[order], x)
        flux = np.interp(wave, stars_model.WAVE, stars_model.phoenix_spectrum(teff) * stars_model.WAVE, left=0, right=0)
        shape = (1 + ((row - np.polyval(ROWS[order], x) - dy) / width) ** 2) ** -2.5
        image += scale * flux * through(order, wave) * shape
    image[-5:], image[:, :5], image[:, -5:] = 0, 0, 0
    return image


@pytest.fixture
def visit(tmp_path, monkeypatch):
    """Write the trace file and centroids, and use the clean trace of another star as the module's profile table."""
    hdus = [fits.PrimaryHDU()]
    for order in range(3):
        wave = np.linspace(0.5, 3.0, 2501)
        x = (wave - WAVES[order][1]) / WAVES[order][0]
        columns = {"WAVELENGTH": wave, "X": x, "Y": np.polyval(ROWS[order], x), "THROUGHPUT": through(order, wave)}
        hdus.append(fits.BinTableHDU.from_columns([fits.Column(k, "D", array=v) for k, v in columns.items()],
                                                  name="ORDER", ver=order + 1))  # fmt: skip
    fits.HDUList(hdus).writeto(tmp_path / "spectrace.fits")
    column = np.arange(2048)
    rows = [np.polyval(p, column) for p in ROWS]
    table = [column, *(np.where(r < 251, r, np.nan) for r in rows)]
    header = "# a\n# b\n# c\nxpos,ypos o1,ypos o2,ypos o3\n"
    lines = (",".join("" if np.isnan(v) else str(v) for v in line) for line in zip(*table, strict=True))
    (tmp_path / "centroids.csv").write_text(header + "\n".join(lines) + "\n")
    clean = tmp_path / "clean_deepframe.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(scene(4600, 700.0, 0, 0))]).writeto(clean)
    monkeypatch.setattr(stars_model, "PROFILES", tmp_path / "profiles.csv")
    stars_model.write_profiles(tmp_path / "profiles.csv", [(clean, tmp_path / "centroids.csv")])
    return tmp_path


def listed(**changes) -> dict:
    """Return a listed star of 1/500 of the host's Gaia RP light."""
    return {"gaia_dr3": "1", "rp_mag": 10 + 2.5 * np.log10(500), "host_rp_mag": 10.0, "teff": 3200,
            "offset_px": list(PREDICTED), "source": "test"} | changes  # fmt: skip


def fit(visit: Path, frame: np.ndarray, star: dict) -> tuple[np.ndarray, list[dict]]:
    """Run the model on a frame."""
    centroids = stars_model.read_centroids(visit / "centroids.csv")
    return stars_model.model_field_stars(frame, centroids, visit / "spectrace.fits", [star], HOST_TEFF)


@pytest.mark.parametrize("offset", [(-958.0, -51.0), (-920.0, -39.0)])
def test_a_known_star_is_recovered_and_removed_from_both_orders(visit, offset):
    """The fit returns the injected offset and brightness, and both orders' spectra lose the star's light alone."""
    target, light = scene(HOST_TEFF, 1000.0, 0, 0), scene(3200, 1.15 * 1000 / 500, *offset)
    noise = np.random.default_rng(6).standard_normal(target.shape) * 2e-3 * np.sqrt(target)
    image, (record,) = fit(visit, target + light + noise, listed())
    assert record["offset_px"] == pytest.approx(offset, abs=0.6)
    assert record["brightness"] == pytest.approx(1.15, rel=0.02)
    assert record["squared_residual_left"] < 0.1
    assert 0 < record["brightness_error"] < 0.05
    centroids = stars_model.read_centroids(visit / "centroids.csv")
    for order in (0, 1):
        added, taken = (stars_model.box_sum(im, centroids[order]) for im in (light, image))
        lit = np.isfinite(centroids[order])
        assert np.nanmax(added) > 0
        assert np.abs(taken - added)[lit].max() < 0.05 * added[lit].max()
    # exoTEDRF's frames are 0 there, and a column with no flux in any integration is dropped later
    assert not image[-5:].any()
    assert not image[:, :5].any()
    assert not image[:, -5:].any()


def test_a_fit_that_does_not_find_the_star_is_refused(visit, monkeypatch):
    """No star, a star outside the search, one of the wrong brightness, and a search cut short all stop the visit."""
    target = scene(HOST_TEFF, 1000.0, 0, 0)
    target += np.random.default_rng(7).standard_normal(target.shape) * 2e-3 * np.sqrt(target)
    with pytest.raises(RuntimeError, match=r"bound|brightness"):
        fit(visit, target, listed())
    with pytest.raises(RuntimeError, match="at the bound"):
        fit(visit, target + scene(3200, 2.0, PREDICTED[0] - 60, PREDICTED[1]), listed())
    with pytest.raises(RuntimeError, match="fitted brightness"):
        fit(visit, target + scene(3200, 6.0, -958.0, -51.0), listed())
    monkeypatch.setattr(stars_model, "MAX_STEPS", 3)
    with pytest.raises(RuntimeError, match="did not converge"):
        fit(visit, target + scene(3200, 2.0, -958.0, -51.0), listed())


def test_a_star_the_model_cannot_reach_is_refused():
    """Refused before any reduction: SUBSTRIP96, a star to the right, a Teff outside the spectra, a missing input."""
    stars_model.check_star(listed(), 256)
    with pytest.raises(ValueError, match="SUBSTRIP256"):
        stars_model.check_star(listed(), 96)
    with pytest.raises(ValueError, match="offset_px"):
        stars_model.check_star(listed(offset_px=[-20.0, 0.0]), 256)
    with pytest.raises(ValueError, match="outside the spectra"):
        stars_model.check_star(listed(teff=2000), 256)
    with pytest.raises(ValueError, match="keys"):
        stars_model.check_star({k: v for k, v in listed().items() if k != "source"}, 256)


def test_the_survey_lists_stars_on_two_visits_only():
    """The 0.25 sigma rule names WASP-39b and WASP-96b; every listed star passes the driver's check."""
    table = reduce.load_targets()
    visits = [t for t, v in table.items() if isinstance(v, dict) and v.get("mode") == "SOSS"]
    stars = {t: soss_stage123.visit_settings(table, t)["field_stars"] for t in visits}
    assert sorted(t for t, found in stars.items() if found) == ["WASP-39b_SOSS", "WASP-96b_SOSS"]
    for star in (s for found in stars.values() for s in found):
        stars_model.check_star(star, 256)
