"""The row-by-row noise of the NIRCam frames, measured in the unlit columns."""

from types import SimpleNamespace

import nircam_rows
import numpy as np
import pytest
import reduce
import xarray as xr
from eureka.S3_data_reduction import nircam

YWINDOW = [5, 64]
LOG = SimpleNamespace(writelog=lambda *a, **k: None)


def frames(monkeypatch, n_columns=2048):
    """Make Eureka!'s reader return a dimming star on noisy row levels, with bad pixels; return the star's frames."""
    rng = np.random.default_rng(2)
    star = np.zeros((3, 64, n_columns))
    star[:, 28:36, 700:1800] = np.array([1.0, 0.98, 1.0])[:, None, None] * 5000.0
    flux = star + rng.normal(0.0, 30.0, (3, 64, 1))
    dq = np.zeros(flux.shape, np.uint32)
    dq[:, :4] = 1  # reference rows
    dq[:, 10, 1900:1960] = 1  # flagged pixels far off the level, and one that is not finite
    flux[:, 10, 1900:1960] = 1e6
    flux[0, 12, 50] = np.nan
    dq[:, 20, 100] = 4  # another flag leaves the pixel in use
    dims = ("time", "y", "x")

    def read(filename, data, meta, log):
        return xr.Dataset({"flux": (dims, flux.copy()), "dq": (dims, dq)}), meta, log

    monkeypatch.setattr(nircam, "read", read)
    return star


@pytest.mark.parametrize("mode", ["F322W2", "F444W"])
def test_each_row_level_is_removed_and_the_star_keeps_its_depth(monkeypatch, mode):
    star = frames(monkeypatch)
    unlit = reduce.load_targets()["defaults"][mode]["nrcalong"]["unlit_columns"]
    nircam_rows.repair_row_noise(unlit)
    nircam_rows.repair_row_noise(unlit)  # a second call must not wrap the reader again
    data, _, _ = nircam.read("f", None, SimpleNamespace(ywindow=YWINDOW), LOG)
    assert np.allclose(data.flux.values[:, 5:, 700:1800], star[:, 5:, 700:1800], atol=1e-9)


def test_a_row_with_no_good_unlit_pixel_and_a_narrow_frame_are_refused(monkeypatch):
    frames(monkeypatch)
    nircam_rows.repair_row_noise([1900, 1960])
    with pytest.raises(ValueError, match="no good pixel in columns 1900-1960"):
        nircam.read("f", None, SimpleNamespace(ywindow=YWINDOW), LOG)
    frames(monkeypatch, n_columns=1024)
    nircam_rows.repair_row_noise([4, 600])
    with pytest.raises(ValueError, match="1024 columns, not 2048"):
        nircam.read("f", None, SimpleNamespace(ywindow=YWINDOW), LOG)


def test_stage3_of_a_nircam_visit_installs_the_step(monkeypatch, tmp_path):
    """run_stage hands the reader's step the visit's unlit columns before Stage 3 starts."""
    given = []
    monkeypatch.setattr(nircam_rows, "repair_row_noise", given.append)
    monkeypatch.setattr(reduce, "require_repaired_eureka", lambda: None)
    monkeypatch.setattr(reduce, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(reduce, "render", lambda *a: None)

    def stop(*_a):
        raise KeyboardInterrupt  # nothing after the installation is run

    monkeypatch.setattr(reduce, "run_with_disk_poll", stop)
    with pytest.raises(KeyboardInterrupt):
        reduce.run_stage("HD189733b_F444W", "nrcalong", 3)
    assert given == [[4, 600]]
