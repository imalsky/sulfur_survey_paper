"""The MIRI sky left under the trace, and the errors added to the light-curve fit's."""

from types import SimpleNamespace

import extra_errors
import h5py
import miri_sky
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from astropy.io import fits
from eureka.S3_data_reduction import background

ROWS, COLUMNS = np.arange(392, 372, -1), np.arange(11, 60)
SOURCE, BG_HW = 25, 11


def sky_shape(n_groups):
    """Return a sky [row, column] over its level: uneven in both directions, its trace part linear in 1 / groups."""
    shape = 1 + 0.002 * np.random.default_rng(1).standard_normal((416, 72))
    shape[:, COLUMNS[SOURCE] + BG_HW + 1] += 0.004  # Eureka! leaves this column out of the background
    row = np.arange(416)[:, None] / 416
    shape[:, COLUMNS[SOURCE] - 5 : COLUMNS[SOURCE] + 6] += (
        (0.01 - 0.1 / n_groups) * (1 + row) * np.linspace(0.5, 1.5, 11)
    )
    return shape


def blank_file(path, n_groups):
    """Write blank skies of different levels and ramp lengths."""
    sky = [level * sky_shape(n) for level, n in zip((200.0, 350.0, 500.0, 900.0, 300.0), n_groups, strict=True)]
    np.savez(path, sky=sky, n_groups=n_groups, name=np.array(list("abcde")))


def test_stage3_removes_the_sky_left_under_the_trace(tmp_path, monkeypatch):
    """A star on a sky of the blanks' shape comes back alone, whatever the sky level of each integration."""
    blank_file(tmp_path / "blanks.npz", np.array([60, 80, 150, 180, 5]))
    monkeypatch.setattr(miri_sky, "BLANK_SKIES", tmp_path / "blanks.npz")
    monkeypatch.setattr(background, "BGsubtraction", background.BGsubtraction)  # restored after the test
    shape = sky_shape(100)[ROWS][:, COLUMNS].T
    star = np.exp(-0.5 * ((np.arange(COLUMNS.size) - SOURCE) / 1.2)[:, None] ** 2) * np.full(ROWS.size, 3000.0)
    sky = np.array([400.0, 420.0, 380.0])[:, None, None] * shape
    flux = star + sky
    dims = ("time", "y", "x")
    data = xr.Dataset(
        {"flux": (dims, flux), "mask": (dims, np.zeros(flux.shape, bool)), "medflux": (dims[1:], np.median(flux, 0))},
        coords={"time": np.arange(3.0), "y": COLUMNS, "x": ROWS},
        attrs={"mhdr": {"NGROUPS": 100}},
    )
    data.flux.attrs["flux_units"] = "ELECTRONS"
    meta = SimpleNamespace(
        bg_deg=0, skip_bg=False, inst="miri", bg_dir="CxC", ncpu=1, int_start=0, n_int=3, verbose=False,
        bg_y1=SOURCE - BG_HW, bg_y2=SOURCE + BG_HW + 1, p3thresh=5, isrotate=2, bg_method="mean", suffix="calints",
        orders=None, src_ypos=SOURCE, bg_hw=BG_HW, outputdir=str(tmp_path),
    )  # fmt: skip
    log = SimpleNamespace(writelog=lambda *a, **k: None)

    miri_sky.repair_miri_background()
    miri_sky.repair_miri_background()  # a second call must not wrap the repair again
    clean = background.BGsubtraction(data, meta, log, 0)

    assert np.allclose(clean.flux.values, star, atol=1e-3)
    assert np.allclose(clean.medflux.values, star, atol=1e-3)
    assert np.allclose(clean.bg.values, sky, rtol=1e-5)
    with np.load(tmp_path / miri_sky.SKY_EXCESS_FILE) as saved:
        assert list(saved["names"]) == ["a", "b", "c", "d"]  # the 5-group ramp does not match
        assert np.abs(saved["departures"]).max() < 1e-6  # the excess of these blanks is linear in 1 / groups


def test_the_sky_error_is_that_of_a_line_at_a_new_point(tmp_path):
    """One pixel's scatter gives the standard prediction error of a straight-line fit."""
    n_groups = np.array([60, 80, 150, 180, 100])
    noise = 0.01 * np.array([1.0, -2.0, 0.5, 1.5, -1.0])
    sky = np.full((5, 416, 72), 300.0)
    sky[:, ROWS[3], COLUMNS[SOURCE]] *= 1 + noise
    np.savez(tmp_path / "blanks.npz", sky=sky, n_groups=n_groups, name=np.array(list("abcde")))
    got = miri_sky.sky_excess(120, ROWS, COLUMNS, SOURCE, BG_HW, tmp_path / "blanks.npz")
    x = 1 / n_groups
    slope, intercept = np.polyfit(x, noise, 1)
    left = noise - intercept - slope * x
    spread = 1 + 1 / 5 + (1 / 120 - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2)
    assert got.correction[SOURCE, 3] == pytest.approx(intercept + slope / 120, rel=1e-6)
    assert np.sqrt(np.sum(got.departures[:, SOURCE, 3] ** 2)) == pytest.approx(
        np.sqrt(np.sum(left**2) / 3 * spread), rel=1e-6
    )


def test_a_visit_with_too_few_matching_blank_skies_is_refused(tmp_path):
    blank_file(tmp_path / "blanks.npz", np.array([80, 100, 120, 5, 5]))
    with pytest.raises(ValueError, match="3 blank skies have a ramp within a factor 2.0 of 100 groups"):
        miri_sky.sky_excess(100, ROWS, COLUMNS, SOURCE, BG_HW, tmp_path / "blanks.npz")


def test_the_written_errors_are_the_fits_and_the_extra_in_quadrature(tmp_path, monkeypatch):
    """Each bin takes its own unmasked columns, and the depth error is carried as an error of Rp/R*."""
    (tmp_path / "spectrum").mkdir()
    table = pd.DataFrame(
        {"wave": [2.5, 3.5], "bin_width": [0.5, 0.5], "wave_low": [2.0, 3.0], "wave_hig": [3.0, 4.0], "rp/rs": [0.1, 0.2],
         "rp/rs_err_low": [3e-4, 3e-4], "rp/rs_err_hih": [4e-4, 4e-4]}
    )  # fmt: skip
    table.to_csv(tmp_path / "spectrum" / "F322W2_NRCALONG_R100.csv")
    wave = np.array([2.0, 2.2, 2.4, 2.6, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0])
    monkeypatch.setattr(extra_errors, "load_settings", lambda t, d: {"mode": "F322W2", "stage3_revision": 1})
    monkeypatch.setattr(extra_errors, "topdir_of", lambda t: tmp_path)
    monkeypatch.setattr(extra_errors, "newest_dir", lambda *a: "Stage3")
    monkeypatch.setattr(extra_errors, "stage3_columns", lambda *a: (np.arange(10), wave))
    monkeypatch.setattr(extra_errors, "stage3_record", lambda p: {"masked_columns": [8]})
    monkeypatch.setattr(extra_errors, "in_published_mask", lambda s, w: np.zeros(w.size, bool))
    extra_errors.write_total_error("T", "nrcalong")
    got = pd.read_csv(tmp_path / "spectrum" / "F322W2_NRCALONG_R100_total_err.csv", index_col=0)
    extra = 0.0039 * np.array([0.1, 0.2]) / 2 / np.sqrt([4, 4])
    assert got["rp/rs_err_low"].to_numpy() == pytest.approx(np.hypot(3e-4, extra))
    assert got["rp/rs_err_hih"].to_numpy() == pytest.approx(np.hypot(4e-4, extra))
    assert got["rp/rs"].to_list() == [0.1, 0.2]


def test_the_nircam_error_averages_down_over_a_bins_columns():
    depth, columns = np.array([0.0242, 0.0242]), np.array([33, 132])
    assert extra_errors.nircam_error(depth, columns) * 1e6 == pytest.approx([16.4, 8.2], abs=0.1)


def test_the_miri_error_is_the_depth_change_of_the_blanks_scatter_and_of_the_scale():
    """For a box-like profile the leftover sky, its scatter and the depth change are simple sums."""
    n_row, star, sky, depth = 6, 1e6, 2000.0, 0.02
    medflux = np.zeros((49, n_row))
    medflux[20:31] = star / 11
    correction = np.zeros((49, n_row))
    correction[20:31] = 0.01
    departures = correction * np.array([0.12, -0.16])[:, None, None]
    spec = {
        "medflux": medflux, "optspec": np.full(n_row, star), "skylev": np.full(n_row, sky), "source": SOURCE,
    }  # fmt: skip
    in_bin = np.arange(n_row)[None, :] < np.array([[3], [6]])
    maps = {"departures": departures, "correction": correction}
    error = extra_errors.miri_error(np.full(2, depth), in_bin, spec, maps)
    leftover = 11 * 0.01 * sky / star  # the sky left in the spectrum, over the star
    assert error == pytest.approx(depth * leftover * np.hypot(0.2, 0.15), rel=1e-6)


def fitted_slope(light, n_groups, left_over, loss):
    """Return the rate that a ramp fit with the readings' weights gives for a row of `light` DN per reading."""
    curves = extra_errors.AFTER_RESET_CURVES
    x = np.log(light * (n_groups - 2) / extra_errors.AFTER_RESET_CHARGE)
    steps = np.full(n_groups - 3, light * (1 - loss * light))  # between the readings of the slope
    n = min(steps.size, len(curves))
    steps[:n] += [left_over * np.exp(np.polyval(c, x)) for c in curves[:n]]
    reading = np.arange(n_groups - 2)
    distance = np.abs(reading - reading.mean())
    return np.polyfit(reading, np.r_[0.0, np.cumsum(steps)], 1, w=distance**5)[0]  # polyfit squares its weights


@pytest.mark.parametrize(
    ("rate", "n_groups", "sign"), [(24000.0, 7, 1), (3900.0, 29, 1), (690.0, 100, 1), (60.0, 100, -1)]
)
def test_the_shared_miri_errors_are_the_depth_changes_of_a_simulated_transit(rate, n_groups, sign):
    """Ramps with counts left over from the integration before, and with counts lost at a high rate, give these."""
    depth = 1e-5  # small, for the formula is the limit of a shallow transit

    def change(left_over, loss):
        in_transit = fitted_slope(rate * (1 - depth), n_groups, left_over, loss)
        return 1 - in_transit / fitted_slope(rate, n_groups, left_over, loss) - depth

    after_reset, count_rate = extra_errors.miri_shared_errors(np.array([depth]), np.array([rate]), n_groups)
    assert np.sign(after_reset[0]) == sign
    assert change(1.0, 0.0) == pytest.approx(-after_reset[0], rel=0.03)
    assert change(0.0, extra_errors.COUNT_RATE_LOSS) == pytest.approx(-count_rate[0], rel=0.03)


def test_the_count_rate_is_that_of_the_ramp(tmp_path):
    """Stage 3 holds the electrons of a rate over the readings and the reset; a bin's rate is the mean of its rows."""
    n_groups, rate, rows = 40, np.array([2800.0, 2600.0, 2000.0, 1000.0]), np.array([380, 379, 378, 377])
    gain = np.ones((1024, 1032))
    gain[528 + rows, 36] = [3.9, 4.0, 4.2, 4.6]  # electrons per DN, under the trace
    fits.writeto(tmp_path / "gain.fits", gain)
    with h5py.File(tmp_path / "S3_x_SpecData.h5", "w") as f:
        f["optspec"] = np.tile(rate * gain[528 + rows, 36] * (n_groups + 1), (5, 1))
        f["time"] = 59938.0 + 0.15904 * (n_groups + 1) * np.arange(5) / 86400
        f["x"], f["y"], f["centroid_y"] = rows, COLUMNS, np.full(5, 25.2)
        f.attrs["gainfile"] = str(tmp_path / "gain.fits")
    got, readings = extra_errors.read_count_rate(tmp_path, np.array([[1, 1, 0, 0], [0, 0, 1, 1]], bool))
    assert readings == n_groups
    assert got == pytest.approx([2700.0, 1500.0])
