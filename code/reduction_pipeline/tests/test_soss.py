"""Tests of the SOSS path: the conversion of exoTEDRF spectra to Eureka! Stage 3 and the filled configuration."""

import json

import numpy as np
import pytest
import reduce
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


def test_conversion_round_trip(tmp_path):
    """Kept columns, values, units, detector columns, increasing wavelength and the completion file."""
    spectra = exotedrf_file(tmp_path / "x_box_spectra_fullres.fits", T0_BMJD + 0.001 * np.arange(N_INT))
    files = soss_to_specdata.convert_visit(spectra, tmp_path / "top", "HAT-P-12b_SOSS", 1)
    with fits.open(spectra) as h:
        for order, out in zip(soss_to_specdata.ORDERS, files, strict=True):
            ds = xarrayIO.readXR(str(out), verbose=False).sel(order=order)
            wave = 0.5 * (h[f"Wave Low O{order}"].data[0] + h[f"Wave Up O{order}"].data[0])
            dropped = ZERO_COLS + (NAN_COLS if order == 2 else [])
            want_x = sorted(set(range(N_COL)) - set(dropped), key=lambda c: wave[c])
            assert ds.x.values.tolist() == want_x  # the detector column, not the position after sorting
            assert np.all(np.diff(ds.wave_1d.values) > 0)
            np.testing.assert_array_equal(ds.wave_1d.values, wave[want_x])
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
            assert rec == {"target": "HAT-P-12b_SOSS", "detector": f"order{order}", "stage": 3, "variant": "",
                           "stage3_revision": 1, "masked_columns": []}  # fmt: skip
    full_bjd = exotedrf_file(tmp_path / "bjd.fits", T0_BMJD + 2400000.5 + 0.001 * np.arange(N_INT))
    with pytest.raises(ValueError, match="BMJD"):
        soss_to_specdata.read_order(full_bjd, 1)


def test_rendered_yaml_is_complete(tmp_path, monkeypatch):
    """Both passes fill every placeholder, and the first-pass products reach the second pass's keys."""
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    table = {"defaults": {"uncal_dir": "uncal", "SOSS": {"soss_background_file": "bg.npy", "stage3_revision": 1}},
             "V": {"mode": "SOSS", "planet": "HAT-P-12b", "teff": 4665, "logg": 4.614, "feh": -0.2}}  # fmt: skip
    s = soss_stage123.visit_settings(table, "V")
    flags = [tmp_path / f"seg00{i}_pixelflags.fits" for i in (1, 2)]
    passes = {"firstpass": {"soss_timeseries": None, "outlier_maps": None, "centroids": None},
              "secondpass": {"soss_timeseries": tmp_path / "lc.npy", "outlier_maps": flags,
                             "centroids": tmp_path / "c.csv"}}  # fmt: skip
    for name, products in passes.items():
        values = soss_stage123.yaml_values(s, tmp_path / "uncal", [95, -52], products)
        out = soss_stage123.render_yaml(values, tmp_path / name)
        text = out.read_text()
        assert "$" not in text
        c = yaml.safe_load(text)
        assert (c["baseline_ints"], c["st_teff"], c["planet_letter"]) == ([95, -52], 4665, "b")
        assert (c["crds_cache_path"], c["input_dir"]) == (str(tmp_path / "crds"), f"{tmp_path / 'uncal'}/")
        assert c["soss_background_file"] == str(soss_stage123.PAPER / "bg.npy")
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
