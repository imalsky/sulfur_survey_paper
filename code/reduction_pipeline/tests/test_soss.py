"""Tests of the SOSS path: the conversion of exoTEDRF spectra to Eureka! Stage 3 and the filled configuration."""

import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest
import reduce
import run_queue
import soss_stage123
import soss_to_specdata
import yaml
from astraeus import xarrayIO
from astropy.io import fits

N_INT, N_COL = 6, 12
ZERO_COLS = [0, 1, N_COL - 1]  # outside the box extraction: flux exactly 0 in every integration
NAN_COLS = [N_COL - 2]  # order 2 has no wavelength solution at its blue end
T0_BMJD = 60115.3


def exotedrf_file(path, time):
    """Write an exoTEDRF-like Stage 3 file: wavelength falls with column, both orders, edge columns empty."""
    rng = np.random.default_rng(1)
    hdus = [fits.PrimaryHDU()]
    for order, (blue, red) in ((1, (0.85, 2.8)), (2, (0.6, 1.4))):
        centre = np.linspace(red, blue, N_COL)
        half = 0.5 * np.abs(np.gradient(centre))
        low, up = centre - half, centre + half
        if order == 2:
            low[NAN_COLS], up[NAN_COLS] = np.nan, np.nan
        flux = rng.uniform(100.0, 200.0, (N_INT, N_COL))
        flux[:, ZERO_COLS] = 0.0
        flux[2, 5] = 0.0  # one bad point inside the trace
        for name, data in (("Wave Low", low), ("Wave Up", up), ("Flux", flux), ("Flux Err", np.sqrt(flux))):
            arr = np.repeat(data[None], N_INT, axis=0) if data.ndim == 1 else data
            hdus.append(fits.ImageHDU(arr, name=f"{name} O{order}"))
    hdus.append(fits.ImageHDU(time, name="Time"))
    fits.HDUList(hdus).writeto(path)
    return path


def stage3_log(path, *shifts):
    """Write an exoTEDRF Stage 3 log holding the applied wavelength shifts (um) of its runs."""
    path.write_text("".join(f"12:00 - exoTEDRF - INFO - Found a wavelength shift of {s}um\n" for s in shifts))
    return path


def test_conversion_round_trip(tmp_path):
    """Kept columns, values, units, detector columns, increasing wavelength and the completion file."""
    spectra = exotedrf_file(tmp_path / "x_box_spectra_fullres.fits", T0_BMJD + 0.001 * np.arange(N_INT))
    files = soss_to_specdata.convert_visit(spectra, tmp_path / "top", "HAT-P-12b_SOSS", 1, ["order1", "order2"],
                                           stage3_log(tmp_path / "3.log", 0.5, -0.25))  # fmt: skip
    with fits.open(spectra) as h:
        for order, out in zip((1, 2), files, strict=True):
            ds = xarrayIO.readXR(str(out), verbose=False).sel(order=order)
            wave = 0.5 * (h[f"Wave Low O{order}"].data[0] + h[f"Wave Up O{order}"].data[0])
            dropped = ZERO_COLS + (NAN_COLS if order == 2 else [])
            want_x = sorted(set(range(N_COL)) - set(dropped), key=lambda c: wave[c])
            assert ds.x.values.tolist() == want_x  # the detector column, not the position after sorting
            assert np.all(np.diff(ds.wave_1d.values) > 0)
            pixel = {o: np.nanmedian(h[f"Wave Up O{o}"].data[0] - h[f"Wave Low O{o}"].data[0]) for o in (1, 2)}
            shift = 0.25 * (1 + pixel[order] / pixel[1])  # the last logged shift, -0.25, taken out and added as pixels
            assert shift == pytest.approx({1: 0.5, 2: 0.25 * (1 + 0.8 / 1.95)}[order])
            np.testing.assert_allclose(ds.wave_1d.values, wave[want_x] + shift, rtol=0, atol=1e-12)
            np.testing.assert_array_equal(ds.optspec.values, h[f"Flux O{order}"].data[:, want_x])
            np.testing.assert_array_equal(ds.opterr.values, h[f"Flux Err O{order}"].data[:, want_x])
            np.testing.assert_array_equal(ds.time.values, h["Time"].data)
            assert int(ds.optmask.values.sum()) == 1
            assert bool(ds.optmask.values[2, want_x.index(5)])
            units = (ds.wave_1d.attrs["wave_units"], ds.time.attrs["time_units"], ds.optspec.attrs["flux_units"])
            assert units == ("microns", "BMJD_TDB", "DN/s")
            assert ds.attrs["inst"] == "niriss"
            assert out.name == f"S3_hatp12b_soss_order{order}_ap0_bg0_SpecData.h5"
            rec = json.loads((out.parents[1] / reduce.STAGE3_COMPLETE).read_text())
            assert rec.pop("wave_correction_um") == pytest.approx(shift)
            assert rec == {"target": "HAT-P-12b_SOSS", "detector": f"order{order}", "stage": 3, "variant": "",
                           "stage3_revision": 1, "masked_columns": []}  # fmt: skip
    # spectra with neighbouring stars subtracted carry the fits' record into the completion file
    fits_record = [{"gaia_dr3": "1", "offset_px": [-500.0, -20.0], "brightness": 1.02}]
    (tmp_path / soss_stage123.FIELD_STARS_RECORD).write_text(json.dumps(fits_record))
    (out,) = soss_to_specdata.convert_visit(spectra, tmp_path / "stars", "HAT-P-12b_SOSS", 1, ["order1"],
                                            tmp_path / "3.log")  # fmt: skip
    assert json.loads((out.parents[1] / reduce.STAGE3_COMPLETE).read_text())["field_stars"] == fits_record
    full_bjd = exotedrf_file(tmp_path / "bjd.fits", T0_BMJD + 2400000.5 + 0.001 * np.arange(N_INT))
    with pytest.raises(ValueError, match="BMJD"):
        soss_to_specdata.read_order(full_bjd, 1, 0.0)
    with pytest.raises(ValueError, match="no wavelength shift"):
        soss_to_specdata.wave_correction(stage3_log(tmp_path / "none.log"), spectra, 1)


def test_rendered_yaml_is_complete(tmp_path, monkeypatch):
    """Both passes fill every placeholder, and the first-pass products reach the second pass's keys."""
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    monkeypatch.setattr(soss_stage123, "PAPER", tmp_path)  # the background path is relative to the paper folder
    (tmp_path / "data").mkdir()
    np.save(tmp_path / "data" / "bg.npy", np.ones((256, 8)))
    (tmp_path / "uncal").mkdir()
    uncal_header(tmp_path / "uncal" / "a-seg001_nis_uncal.fits", 1793, 256)
    table = {"defaults": {"uncal_dir": "uncal", "SOSS": {"soss_background_file": "data/bg.npy", "stage3_revision": 1}},
             "V": {"mode": "SOSS", "planet": "HAT-P-12b", "teff": 4665, "logg": 4.614, "feh": -0.2}}  # fmt: skip
    s = soss_stage123.visit_settings(table, "V")
    background = soss_stage123.background_for(s, tmp_path / "uncal", tmp_path / "ecf")
    flags = [tmp_path / f"seg00{i}_pixelflags.fits" for i in (1, 2)]
    passes = {"firstpass": {"soss_timeseries": None, "outlier_maps": None, "centroids": None},
              "secondpass": {"soss_timeseries": tmp_path / "lc.npy", "outlier_maps": flags,
                             "centroids": tmp_path / "c.csv"}}  # fmt: skip
    for name, products in passes.items():
        values = soss_stage123.yaml_values(s, tmp_path / "uncal", [95, -52], products, background)
        out = soss_stage123.render_yaml(values, tmp_path / name)
        text = out.read_text()
        assert "$" not in text
        c = yaml.safe_load(text)
        assert (c["baseline_ints"], c["st_teff"], c["planet_letter"]) == ([95, -52], 4665, "b")
        assert (c["crds_cache_path"], c["input_dir"]) == (str(tmp_path / "crds"), f"{tmp_path / 'uncal'}/")
        assert c["soss_background_file"] == str(tmp_path / "data" / "bg.npy")  # SUBSTRIP256: the file itself
        assert c["stage1_kwargs"] == c["stage2_kwargs"] == {"BackgroundStep": {"differential": True}}
        if name == "firstpass":
            assert (c["soss_timeseries"], c["outlier_maps"], c["centroids"]) == ("None", "None", "None")
        else:
            assert c["outlier_maps"] == [str(f) for f in flags]
            assert c["centroids"] == str(tmp_path / "c.csv")


def test_baseline_rule():
    """Out of transit: ending 15 min before first contact or starting 15 min after the last, at the nearest epoch."""
    period, t14_h, cadence_s = 3.0, 2.5, 50.0  # contacts at -+75 min, so the limits are -+90 min (5400 s)
    t0_bjd = 2400000.5 + 60000.0 - 100 * period  # an epoch 100 periods before the visit's transit at 60000.0
    start = 60000.0 + (-12960.0 + cadence_s * np.arange(518)) / 86400.0  # 518 integrations from 3.6 h before
    end = start + cadence_s / 86400.0
    s = {"target": "V", "t0_bjd": t0_bjd, "period": period, "t14_h": t14_h}
    # ends before -5400 s: (i + 1) 50 < 7560, i <= 150; starts after +5400 s: i 50 > 18360, i >= 368
    assert soss_stage123.baseline_integrations(s, start, end) == [151, -150]
    shifted = {**s, "t0_start_bjd": 2400000.5 + 60000.0 + 1000.0 / 86400.0}  # a measured mid-transit wins
    assert soss_stage123.baseline_integrations(shifted, start, end) == [171, -130]
    with pytest.raises(ValueError, match="ephemeris"):
        soss_stage123.baseline_integrations({**s, "t14_h": 7.0}, start, end)


def uncal_header(path, substrt2: int, subsize2: int) -> None:
    """Write an uncal file holding only the primary keywords soss_stage123.py reads for the subarray."""
    fits.PrimaryHDU(header=fits.Header({"FILTER": "CLEAR", "SUBSTRT2": substrt2, "SUBSIZE2": subsize2})).writeto(path)


def test_a_substrip96_visit_gets_its_background_rows_and_order_1_alone(tmp_path, monkeypatch):
    """WASP-166b SOSS (SUBSTRIP96): background rows, order 1 alone, and the order-1 Stage 4 file.

    The background model is cut to the subarray's rows, exoTEDRF's empty order 2 is not converted, and the driver
    renders the order-1 Stage 4 control file from the real targets.toml.
    """
    target = "WASP-166b_SOSS"
    model = np.random.default_rng(2).uniform(1.0, 2.0, (256, 2048))
    np.save(tmp_path / "bg256.npy", model)
    s = soss_stage123.visit_settings(reduce.load_targets(), target)
    s["soss_background_file"] = str(tmp_path / "bg256.npy")
    uncal = tmp_path / "uncal"
    uncal.mkdir()
    uncal_header(uncal / "a-seg001_nis_uncal.fits", 1803, 96)  # JDox: SUBSTRIP96 starts at full-frame row 1803
    background = soss_stage123.background_for(s, uncal, tmp_path / "ecf")
    np.testing.assert_array_equal(np.load(background), model[10:106])
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    products = {"soss_timeseries": None, "outlier_maps": None, "centroids": None}
    out = soss_stage123.render_yaml(
        soss_stage123.yaml_values(s, uncal, [90, -90], products, background), tmp_path / "firstpass.yaml"
    )
    c = yaml.safe_load(out.read_text())
    assert c["soss_background_file"] == str(background)
    assert c["stage1_kwargs"] == c["stage2_kwargs"] == {}  # one background scale

    other = tmp_path / "uncal256"
    other.mkdir()
    uncal_header(other / "b-seg001_nis_uncal.fits", 1793, 256)
    assert soss_stage123.background_for(s, other, tmp_path / "ecf") == tmp_path / "bg256.npy"  # the file as it is
    uncal_header(other / "b-seg002_nis_uncal.fits", 1803, 96)
    with pytest.raises(ValueError, match="one subarray"):
        soss_stage123.background_for(s, other, tmp_path / "ecf")
    low = tmp_path / "uncal_low"
    low.mkdir()
    uncal_header(low / "c-seg001_nis_uncal.fits", 1700, 96)
    with pytest.raises(ValueError, match="outside the background model"):
        soss_stage123.background_for(s, low, tmp_path / "ecf")

    # exoTEDRF's Stage 3 of a SUBSTRIP96 visit: order 1 over the detector, order 2 all zero (no trace on the subarray)
    n_int, n_col = 4, 2048
    hdus = [fits.PrimaryHDU()]
    for order, (blue, red) in ((1, (0.84, 2.83)), (2, (0.6, 1.4))):
        centre = np.linspace(red, blue, n_col)
        half = 0.5 * np.abs(np.gradient(centre))
        flux = np.full((n_int, n_col), 150.0 if order == 1 else 0.0)
        for name, data in (("Wave Low", centre - half), ("Wave Up", centre + half), ("Flux", flux),
                           ("Flux Err", np.sqrt(flux))):  # fmt: skip
            arr = np.repeat(data[None], n_int, axis=0) if data.ndim == 1 else data
            hdus.append(fits.ImageHDU(arr, name=f"{name} O{order}"))
    hdus.append(fits.ImageHDU(T0_BMJD + 0.001 * np.arange(n_int), name="Time"))
    spectra = tmp_path / "w166_box_spectra_fullres.fits"
    fits.HDUList(hdus).writeto(spectra)
    top, log = tmp_path / "top", stage3_log(tmp_path / "3.log", 0.0)
    with pytest.raises(ValueError, match="no column with a wavelength and flux"):
        soss_to_specdata.convert_visit(spectra, top / "both", target, 1, ["order1", "order2"], log)
    files = soss_to_specdata.convert_visit(spectra, top, target, s["stage3_revision"], reduce.detectors(target), log)
    assert [f.parents[2].parent.name for f in files] == ["order1"]
    assert not (top / "order2").exists()

    settings = reduce.load_settings(target, "order1")
    reduce.render(settings, 4, top, tmp_path / "ecf4", "sci")
    ecf = (tmp_path / "ecf4" / f"S4_{settings['label']}.ecf").read_text()
    assert re.search(r"^s4_order +1 ", ecf, re.MULTILINE)
    assert re.search(r"^mask_columns +\[\]", ecf, re.MULTILINE)
    lo, hi = np.loadtxt(top / "order1" / "bins_sci.txt", unpack=True)
    assert lo.size > 100
    assert lo.min() >= 0.85
    assert hi.max() <= 2.81 + 1e-6


def exotedrf_python() -> Path:
    """Return the exoTEDRF interpreter the queue runs the SOSS parts with; skip the test where it is not installed."""
    python = Path(run_queue.EXOTEDRF_PYTHON)
    if not python.exists():
        pytest.skip(f"no exoTEDRF interpreter at {python}")
    return python


@pytest.mark.parametrize(("first_row", "n_rows"), [(1793, 256), (1803, 96)])
def test_background_scales_on_each_side_of_the_step(tmp_path, monkeypatch, first_row, n_rows):
    """Run exoTEDRF's step as the driver does, on a stepped background whose two sides have different scales.

    SUBSTRIP256 gets both scales back at the group and the integration level. SUBSTRIP96 gets the scale before the
    step on both sides. The keywords are accepted, and a misspelt step or step keyword is refused.
    """
    python = exotedrf_python()
    column = np.arange(2048)
    model = np.tile(1.0 + 0.6 * np.clip((column - 695) / 10, 0, 1) + 1e-4 * column, (256, 1))
    np.save(tmp_path / "bg.npy", model)
    (tmp_path / "uncal").mkdir()
    uncal_header(tmp_path / "uncal" / "a-seg001_nis_uncal.fits", first_row, n_rows)
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    s = {"target": "V", "soss_background_file": str(tmp_path / "bg.npy"), "planet": "Vb", "teff": 5000, "logg": 4.5,
         "feh": 0.0}  # fmt: skip
    background = soss_stage123.background_for(s, tmp_path / "uncal", tmp_path)
    products = {"soss_timeseries": None, "outlier_maps": None, "centroids": None}
    values = soss_stage123.yaml_values(s, tmp_path / "uncal", [2, -2], products, background)
    rendered = soss_stage123.render_yaml(values, tmp_path / "firstpass.yaml")
    script = Path(__file__).parent / "exotedrf_background.py"
    env = {**os.environ, **soss_stage123.ONE_THREAD, "MPLBACKEND": "Agg", "PYTHONPATH": str(script.parents[1])}
    done = subprocess.run([python, "-B", "-s", script, rendered, tmp_path / "out.npz"], cwd=tmp_path, env=env,
                          capture_output=True, text=True, check=False)  # fmt: skip
    assert done.returncode == 0, done.stderr[-3000:]
    with np.load(tmp_path / "out.npz") as out:
        for left in out["left"]:
            before, after = left[:, :690], left[:, 710:]
            assert abs(np.median(before)) < 1e-3  # of a background of about 1
            wanted = 0.0 if n_rows == 256 else np.median(out["truth"][:, 710:]) * (1 - 0.85 / 0.79)
            assert np.median(after) == pytest.approx(wanted, abs=2e-3)
        accepted, bad_key, bad_step = out["refused"][:6].reshape(2, 3).T
        assert (accepted == "").all()
        assert all("diferential" in m for m in bad_key)
        assert all("BackgroundStp" in m for m in bad_step)
        assert "BackgroundStep" in out["refused"][6]  # run_stage3 would ignore it


def test_only_part_2_gets_the_field_stars_and_their_record_ends_beside_the_spectra(tmp_path, monkeypatch):
    """A visit without a listed star gets the same commands as before."""
    commands = []

    class Done:
        args = ()

        def wait(self):
            return 0

    def start(cmd, _env, _log, _cpu=None):
        commands.append(cmd)
        return Done()

    monkeypatch.setattr(soss_stage123, "start", start)
    for name, stars in (("without", None), ("with", tmp_path / "stars.npz")):
        out = tmp_path / name / soss_stage123.OUT
        for file in ("Stage1/a_jump.fits", "Stage2/a_badpixstep.fits", "Stage3/a_box_spectra_fullres.fits"):
            (out / file).parent.mkdir(parents=True)
            (out / file).touch()
        if stars:
            (out / "Stage2" / soss_stage123.FIELD_STARS_RECORD).touch()
        spectra = soss_stage123.run_pass(
            name, Path("c.yaml"), tmp_path / name, False, ["py", "part"], {}, tmp_path, stars
        )
        assert spectra.with_name(soss_stage123.FIELD_STARS_RECORD).exists() == bool(stars)
    without, with_stars = commands[:4], commands[4:]
    assert without[2] == ["py", "part", "c.yaml", "2", str(tmp_path / "without")]
    assert with_stars[2] == [*without[2][:-1], str(tmp_path / "with"), "--field-stars", str(tmp_path / "stars.npz")]
    assert not any("--field-stars" in c for c in (with_stars[0], with_stars[1], with_stars[3]))


def test_a_constant_star_leaves_no_trace_in_the_depth(tmp_path):
    """Run exoTEDRF's 1/f step at both levels on a transit beside a constant star (exotedrf_field_stars.py)."""
    script = Path(__file__).parent / "exotedrf_field_stars.py"
    env = {**os.environ, **soss_stage123.ONE_THREAD, "MPLBACKEND": "Agg", "PYTHONPATH": str(script.parents[1])}
    done = subprocess.run([exotedrf_python(), "-B", "-s", script, tmp_path / "out.npz"], cwd=tmp_path, env=env,
                          capture_output=True, text=True, check=False)  # fmt: skip
    assert done.returncode == 0, done.stderr[-3000:]
    with np.load(tmp_path / "out.npz") as out:
        # The star lies outside the target's box, so what it does to the depth, ppm, is the 1/f step's doing alone.
        assert out["left_in"] > 50
        assert out["subtracted"] == pytest.approx(0.0, abs=1.0)


def test_a_published_mask_keeps_its_columns_out_of_both_grids_and_the_white_light(tmp_path, monkeypatch):
    """WASP-39b SOSS order 1 through Eureka! Stage 4: no masked column reaches a channel or the white light curve.

    The masked columns carry a flux 10^4 times the others, so one that reached any light curve would show at once.
    """
    import crds  # noqa: PLC0415  (the driver's Python only)
    from eureka.S4_generate_lightcurves import s4_genLC  # noqa: PLC0415  (the driver's Python only)

    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    # Eureka! asks the CRDS server for the context when it loads the Stage 3 meta file; the test stays offline
    monkeypatch.setenv("CRDS_SERVER_URL", "https://jwst-crds.stsci.edu")
    monkeypatch.setattr(crds, "get_context_name", lambda _observatory: "jwst_1293.pmap")
    target, n_int, n_col = "WASP-39b_SOSS", 40, 2048
    s = reduce.load_settings(target, "order1")
    centre = np.linspace(2.83, 0.84, n_col)
    half = 0.5 * np.abs(np.gradient(centre))
    flux = 150.0 * (1.0 + 1e-3 * np.random.default_rng(3).standard_normal((n_int, n_col)))
    hit = reduce.in_published_mask(s, centre)
    flux[:, hit] = 1e6
    hdus = [fits.PrimaryHDU()]
    for order in (1, 2):
        for name, data in (("Wave Low", centre - half), ("Wave Up", centre + half), ("Flux", flux),
                           ("Flux Err", np.sqrt(flux))):  # fmt: skip
            arr = np.repeat(data[None], n_int, axis=0) if data.ndim == 1 else data
            hdus.append(fits.ImageHDU(arr if order == 1 else np.zeros_like(arr), name=f"{name} O{order}"))
    hdus.append(fits.ImageHDU(T0_BMJD + 0.001 * np.arange(n_int), name="Time"))
    spectra = tmp_path / "w39_box_spectra_fullres.fits"
    fits.HDUList(hdus).writeto(spectra)
    top = tmp_path / "top"
    soss_to_specdata.convert_visit(spectra, top, target, s["stage3_revision"], ["order1"],
                                   stage3_log(tmp_path / "3.log", 0.0))  # fmt: skip
    for variant in ("sci", "pub"):
        ecf_dir = tmp_path / f"ecf_{variant}"
        reduce.render(s, 4, top, ecf_dir, variant)
        ecf = ecf_dir / f"S4_{s['label']}.ecf"
        text = ecf.read_text()
        assert re.search(r"^mask_columns +\[(.*)\]", text, re.MULTILINE).group(1) == ", ".join(
            str(x) for x in np.flatnonzero(hit)
        )
        for key, value in (("compute_ld", "False"), ("isplots_S4", "0"), ("verbose", "False")):  # no model, no plots
            text = re.sub(rf"^{key} .*$", f"{key} {value}", text, flags=re.MULTILINE)
        ecf.write_text(text)
        s4_genLC.genlc(s["label"], ecf_path=f"{ecf_dir}/")
        (lc,) = (top / "order1" / f"Stage4_{variant}").glob("S4_*/ap0_bg0/*_LCData.h5")
        ds = xarrayIO.readXR(str(lc), verbose=False)
        assert ds.data.shape[0] == len(np.loadtxt(top / "order1" / f"bins_{variant}.txt"))
        assert float(np.nanmax(ds.data.values)) < 200.0
        assert float(np.nanmax(ds.flux_white.values)) < 200.0
