"""The MIRI sky left under the trace, and the errors added to the light-curve fit's."""

from types import SimpleNamespace

import extra_errors
import miri_sky
import numpy as np
import pytest
import xarray as xr
from eureka.S3_data_reduction import background

ROWS, COLUMNS = np.arange(392, 372, -1), np.arange(11, 60)
SOURCE, BG_HW = 25, 11


def blank_file(path, bump, n_groups):
    """Write blank skies of different levels whose sky under the trace is brighter by the fraction `bump`."""
    level = np.array([200.0, 350.0, 500.0, 900.0])[:, None, None]
    shape = np.zeros((416, 72))
    shape[:, COLUMNS[SOURCE] - 5 : COLUMNS[SOURCE] + 6] = bump
    gradient = 1 + np.arange(416)[:, None] / 416
    np.savez(path, sky=level * gradient * (1 + shape), n_groups=n_groups, name=np.array(list("abcd")))


def test_stage3_removes_the_sky_left_under_the_trace(tmp_path, monkeypatch):
    """A star on a sky of the blanks' shape comes back alone, whatever the sky level of each integration."""
    blank_file(tmp_path / "blanks.npz", 0.01, np.array([80, 100, 150, 5]))
    measured = miri_sky.sky_excess(100, ROWS, COLUMNS, SOURCE, BG_HW, tmp_path / "blanks.npz")
    assert list(measured.names) == ["a", "b", "c"]  # the 5-group ramp does not match
    monkeypatch.setattr(miri_sky, "sky_excess", lambda *a: measured)
    monkeypatch.setattr(background, "BGsubtraction", background.BGsubtraction)  # restored after the test
    under = np.zeros((COLUMNS.size, ROWS.size))
    under[SOURCE - 5 : SOURCE + 6] = 0.01
    star = np.exp(-0.5 * ((np.arange(COLUMNS.size) - SOURCE) / 1.2)[:, None] ** 2) * np.full(ROWS.size, 3000.0)
    sky = np.array([400.0, 420.0, 380.0])[:, None, None]
    flux = star + sky * (1 + under)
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
    assert np.allclose(clean.bg.values, sky * (1 + under), rtol=1e-6)
    assert (tmp_path / miri_sky.SKY_EXCESS_FILE).exists()


def test_a_visit_with_too_few_matching_blank_skies_is_refused(tmp_path):
    blank_file(tmp_path / "blanks.npz", 0.01, np.array([80, 100, 5, 5]))
    with pytest.raises(ValueError, match="2 blank skies have a ramp within a factor 2.0 of 100 groups"):
        miri_sky.sky_excess(100, ROWS, COLUMNS, SOURCE, BG_HW, tmp_path / "blanks.npz")


def test_the_nircam_error_averages_down_over_a_bins_columns():
    depth, columns = np.array([0.0242, 0.0242]), np.array([33, 132])
    assert extra_errors.nircam_error(depth, columns) * 1e6 == pytest.approx([16.4, 8.2], abs=0.1)


def test_the_miri_error_is_the_depth_change_of_the_blanks_scatter_and_of_the_scale():
    """For a box-like profile the leftover sky, its scatter and the depth change are simple sums."""
    n_row, star, sky, depth = 6, 1e6, 2000.0, 0.02
    medflux = np.zeros((49, n_row))
    medflux[20:31] = star / 11
    median = np.zeros((49, n_row))
    median[20:31] = 0.01
    each = median * np.array([0.8, 1.0, 1.2])[:, None, None]
    spec = {
        "medflux": medflux, "optspec": np.full(n_row, star), "skylev": np.full(n_row, sky), "source": SOURCE,
    }  # fmt: skip
    in_bin = np.arange(n_row)[None, :] < np.array([[3], [6]])
    error = extra_errors.miri_error(np.full(2, depth), in_bin, spec, {"each": each, "median": median})
    leftover = 11 * 0.01 * sky / star  # the sky left in the spectrum, over the star
    assert error == pytest.approx(depth * leftover * np.hypot(0.2, 0.15), rel=1e-6)
