"""Stage 3: the repairs, the static-flag rule, and the revision guards on its output."""

import json
import os
from pathlib import Path
from types import SimpleNamespace

import compare
import numpy as np
import pytest
import reduce
from astropy.io import fits
from driver_helpers import N_INT, REVISION, stage3, stage4


def test_the_median_frame_clip_flags_a_bad_pixel_in_a_row_that_holds_a_masked_pixel(monkeypatch):
    from types import SimpleNamespace

    from eureka.S3_data_reduction import optspex

    monkeypatch.setattr(optspex, "sigma_clip", optspex.sigma_clip)  # restored after the test
    rng = np.random.default_rng(0)
    level, hot = 5000.0, 27000.0
    frame = np.ma.masked_array(level + 50.0 * rng.normal(size=(3, 200)), mask=np.zeros((3, 200), bool))
    frame[:, 50] = hot  # one bad pixel per row
    frame[1, 10] = np.ma.masked  # row 1 also holds a masked pixel, as every real row does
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
    meta = SimpleNamespace(
        gain=None, gainfile=str(gain_file), expand=1, ywindow=[0, ny], xwindow=[0, nx], verbose=False
    )
    log = SimpleNamespace(writelog=lambda *args, **kwargs: None)

    reduce.repair_gain_map_cut()
    reduce.repair_gain_map_cut()  # a second call must not wrap the repair again
    data = bright2flux.dn2electrons(data, meta, log)

    # the science subarray starts 10 rows and 0 columns into the map; the shipped cut starts at row 11, column 1
    assert np.array_equal(data.flux.values[0], (1000.0 * rows + cols)[10 : 10 + ny, :nx])
    assert np.array_equal(data.v0.values[0], data.flux.values[0] ** 2)
    assert meta.gain is None


def test_a_stage3_run_of_an_older_recipe_is_refused(tmp_path):
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    run = tmp_path / "nrs1" / "Stage3" / "S3_test_run1"
    for variant in ("sci", "pub"):
        stage4(tmp_path, "nrs1", variant, np.arange(3.0), np.ones(3))
    (tmp_path / "orbit.json").write_text("{}")
    done = (run / reduce.STAGE3_COMPLETE).stat().st_mtime
    lc = {
        v: tmp_path / "nrs1" / f"Stage4_{v}" / "S4_test_run1" / "ap4_bg8" / "S4_test_LCData.h5" for v in ("sci", "pub")
    }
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


@pytest.mark.parametrize(
    ("case", "error", "message"),
    [
        ("no_output", FileNotFoundError, "no output under"),
        ("no_revision", ValueError, "read only against its mode's stage3_revision"),
        ("unfinished", FileNotFoundError, f"S3_test_run2 has no {reduce.STAGE3_COMPLETE} file: it did not finish"),
    ],
)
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
    """Only a pixel flagged in every integration, within one row of the trace, masks its column and those beside it."""
    n_int, ny, nx = 4, 32, 400
    trace = np.round(10 + 6 * np.arange(nx) / nx).astype(int)  # tilted, as on the detector
    sci = np.ones((n_int, ny, nx))
    sci[:, trace, np.arange(nx)] = 1000.0
    dq = np.zeros((n_int, ny, nx), dtype=np.uint32)
    dq[:, trace[120] + 1, 120] = reduce.DO_NOT_USE  # beside the trace, every integration: masked with 119 and 121
    dq[:, trace[200] + 5, 200] = reduce.DO_NOT_USE  # far from the trace: kept
    dq[:2, trace[250], 250] = reduce.DO_NOT_USE  # on the trace, half of the integrations: kept
    dq[:, trace[300] - 1, 300] = 4  # another data-quality bit: kept
    sci[:, trace[160] + 9, 160] = 5000.0  # an unflagged hot pixel far from the trace ...
    dq[:, trace[160] + 9 - 1, 160] = reduce.DO_NOT_USE  # ... with a flagged pixel beside it: kept
    dq[:, trace[60], 60] = reduce.DO_NOT_USE  # outside the window: not listed
    write_calints(tmp_path / "x_calints.fits", sci, dq, 1)

    assert reduce.static_dq_columns([str(tmp_path / "x_calints.fits")], [100, 390], [1, 30], 1) == [119, 120, 121]
    # MIRI LRS disperses along array rows (DISPAXIS 2): the same images transposed give the same detector indices,
    # read in ywindow (Eureka! labels MIRI's x with detector rows)
    write_calints(tmp_path / "miri_calints.fits", np.swapaxes(sci, 1, 2), np.swapaxes(dq, 1, 2), 2)
    miri = [str(tmp_path / "miri_calints.fits")]
    assert reduce.static_dq_columns(miri, [1, 30], [100, 390], 1) == [119, 120, 121]
    neighbours = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")["static_flag_neighbours"]
    assert reduce.static_dq_columns(miri, [1, 30], [100, 390], neighbours) == [120]  # MIRI keeps the rows beside it
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(sci, name="SCI"), fits.ImageHDU(dq, name="DQ")]).writeto(
        tmp_path / "noaxis_calints.fits"
    )
    with pytest.raises(ValueError, match="DISPAXIS None"):
        reduce.static_dq_columns([str(tmp_path / "noaxis_calints.fits")], [100, 390], [1, 30], 1)

    # A flagged trace pixel in the first or last window column, on a trace one row wide: the column's own brightest
    # row is then noise, and the rows of its neighbours must place the trace.
    sci = np.random.default_rng(3).normal(0.0, 1.0, (n_int, ny, nx))
    sci[:, 15, :] += 1000.0
    for column, expected in ((100, [100, 101]), (389, [388, 389])):
        dq = np.zeros((n_int, ny, nx), dtype=np.uint32)
        dq[:, 15, column] = reduce.DO_NOT_USE
        path = tmp_path / f"edge{column}_calints.fits"
        write_calints(path, sci, dq, 1)
        assert reduce.static_dq_columns([str(path)], [100, 390], [1, 30], 1) == expected

    empty = tmp_path / "empty_calints.fits"
    write_calints(empty, sci[:0], dq[:0], 1)
    with pytest.raises(ValueError, match="no integration to read"):
        reduce.static_dq_columns([str(empty)], [100, 390], [1, 30], 1)


def write_calints(path, sci: np.ndarray, dq: np.ndarray, dispaxis: int) -> None:
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(sci, fits.Header({"DISPAXIS": dispaxis}), name="SCI"),
            fits.ImageHDU(dq, name="DQ"),
        ]
    ).writeto(path)


@pytest.mark.parametrize(
    ("target", "det", "repaired"),
    [("WASP-39b", "nrs1", True), ("WASP-39b_F322W2", "nrcalong", False), ("WASP-39b_MIRI_LRS", "mirimage", False)],
)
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
