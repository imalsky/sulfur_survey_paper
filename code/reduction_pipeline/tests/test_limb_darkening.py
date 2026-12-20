"""Limb darkening: the driver model, the Eureka! repairs, and the band and row refusals."""

from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pytest
from eureka.lib.readECF import MetaClass
from eureka.S4_generate_lightcurves import generate_LD
from exotic_ld import StellarLimbDarkening

import ld_repairs
import prefetch_ld
import reduce
from driver_helpers import N_INT, stage3


def test_stage4_limb_darkening_comes_from_the_driver_model(tmp_path):
    """The rendered Stage 4 file points Eureka! at the driver's model, and Eureka! reads it back as written.

    The model star follows the quadratic law exactly, with u1 stepping at 4 um, so Eureka!'s fit must return the
    coefficients of each bin's side: a flipped mu axis or a wrong wavelength unit would not.
    """
    u1_blue, u1_red, u2, step_um = 0.08, 0.12, 0.18, 4.0
    wave_aa = np.arange(27000.0, 53000.0, 100.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])  # ExoTiC-LD's order
    u1 = np.where(wave_aa < 40000.0, u1_blue, u1_red)[:, None]  # the step in angstroms, written out
    intensity = (1.0 + wave_aa / 1e5)[:, None] * (1.0 - u1 * (1.0 - mus) - u2 * (1.0 - mus) ** 2)
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    with h5py.File(tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5", "a") as f:
        f["x"], f["wave_1d"] = np.arange(700, 1900), np.linspace(2.9, 5.1, 1200)
    s = dict(reduce.load_settings("WASP-166b", "nrs1"), sci_bins="R100:3.6:4.4", exotic_ld_direc=str(tmp_path))
    ecf_dir = tmp_path / "ecf"
    reduce.render(s, 4, tmp_path, ecf_dir, "sci")
    prefetch_ld.write_intensity_file(ecf_dir / reduce.LD_MODEL_FILE, wave_aa, mus, intensity, "test")
    (tmp_path / "Sensitivity_files").mkdir()
    np.savetxt(
        tmp_path / "Sensitivity_files" / "JWST_NIRSpec_G395M_throughput.csv",
        np.column_stack([wave_aa, np.ones_like(wave_aa)]),
        delimiter=",",
        header="wave,tp",
        comments="",
    )

    meta = MetaClass(str(ecf_dir), f"S4_{s['label']}.ecf")
    assert (meta.exotic_ld_grid, meta.custom_si_grid) == ("custom", str(ecf_dir / reduce.LD_MODEL_FILE))
    lo, hi = np.loadtxt(meta.wave_input, unpack=True)
    meta.__dict__.update(
        inst="nirspec",
        filter="G395M",
        isplots_S4=0,
        verbose=False,
        exotic_ld_file=None,
        wave_low=lo,
        wave_hi=hi,
        nspecchan=lo.size,
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    quad = generate_LD.exotic_ld(meta, spec, SimpleNamespace(writelog=lambda *_a, **_k: None))[1]
    blue, red = np.append(lo[1:], hi[-1]) <= step_um, lo >= step_um  # Eureka!'s band ends at the next lower edge
    assert min(blue.sum(), red.sum()) > 5
    assert np.allclose(quad[blue], [u1_blue, u2], rtol=0, atol=1e-8)
    assert np.allclose(quad[red], [u1_red, u2], rtol=0, atol=1e-8)


def test_limb_darkening_of_a_bin_before_a_gap_is_its_own(tmp_path, monkeypatch):
    """Eureka! 1.4 runs a band to the next bin's lower edge; repaired, a bin before a gap stops at its own edge.

    The model star follows the quadratic law with u1 stepping at 4 um. The first bin ends at 3.9 um and the next
    starts at 4.1 um, so as shipped its band crosses the step and mixes the two u1; repaired it is u1_blue exactly.
    On a contiguous grid the repaired coefficients equal the shipped ones.
    """
    u1_blue, u1_red, u2 = 0.08, 0.12, 0.18
    wave_aa = np.arange(27000.0, 53000.0, 100.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])
    u1 = np.where(wave_aa < 40000.0, u1_blue, u1_red)[:, None]
    intensity = (1.0 + wave_aa / 1e5)[:, None] * (1.0 - u1 * (1.0 - mus) - u2 * (1.0 - mus) ** 2)
    model = tmp_path / reduce.LD_MODEL_FILE
    prefetch_ld.write_intensity_file(model, wave_aa, mus, intensity, "test")
    (tmp_path / "Sensitivity_files").mkdir()
    np.savetxt(
        tmp_path / "Sensitivity_files" / "JWST_NIRSpec_G395M_throughput.csv",
        np.column_stack([wave_aa, np.ones_like(wave_aa)]),
        delimiter=",",
        header="wave,tp",
        comments="",
    )

    def meta(lo, hi):
        return SimpleNamespace(
            exotic_ld_file=None,
            inst="nirspec",
            filter="G395M",
            exotic_ld_grid="custom",
            custom_si_grid=str(model),
            exotic_ld_direc=str(tmp_path),
            minmu=0.1,
            isplots_S4=0,
            verbose=False,
            wave_low=np.array(lo),
            wave_hi=np.array(hi),
            nspecchan=len(lo),
        )

    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    gapped = ([3.8, 4.1], [3.9, 4.2])
    contiguous = ([3.6, 3.7, 3.8], [3.7, 3.8, 3.9])
    monkeypatch.setattr(generate_LD, "exotic_ld", generate_LD.exotic_ld)  # restored after the test
    shipped_gapped = generate_LD.exotic_ld(meta(*gapped), spec, log)[1]
    shipped_contiguous = generate_LD.exotic_ld(meta(*contiguous), spec, log)
    assert not np.allclose(shipped_gapped[0], [u1_blue, u2], rtol=0, atol=1e-3)  # the band crossed the step
    ld_repairs.repair_ld_bands()
    m = meta(*gapped)
    repaired = generate_LD.exotic_ld(m, spec, log)
    assert np.allclose(repaired[1], [[u1_blue, u2], [u1_red, u2]], rtol=0, atol=1e-8)
    assert m.nspecchan == 2  # the meta is handed back as it came
    assert list(m.wave_low) == gapped[0]
    assert [c.shape[0] for c in repaired] == [2] * 6
    for a, b in zip(generate_LD.exotic_ld(meta(*contiguous), spec, log), shipped_contiguous, strict=True):
        np.testing.assert_array_equal(a, b)


def test_limb_darkening_band_is_integrated_whole(tmp_path, monkeypatch):
    """ExoTiC-LD 3.2.1 integrates a band only between its first and last throughput sample; repaired, all of it.

    The model star has the MPS-ATLAS rows around 1 um: 20 A apart up to 9990 A, then 50 A apart from 10025 A, each
    the mean of its interval (edges 9980, 10000, 10050, ... A: the rows are not centred on the midpoints between
    them), with linear-law u alternating 0.2 and 0.6 from row to row. The throughput rises linearly and is sampled
    every 39.68 A, as the SOSS order-1 file is. The band 9985-10070 A starts and ends inside an interval. Its exact u
    is each row's u weighted by the throughput integrated over the row's part of the band. As shipped, only
    10006.2-10045.9 A, between the two throughput samples in the band, is used.
    """
    band_um = ([0.9985], [1.007])
    wave_aa = np.concatenate([np.arange(8010.0, 10000.0, 20.0), np.arange(10025.0, 11000.0, 50.0)])
    half_aa = np.where(wave_aa < 10000.0, 10.0, 25.0)
    mus = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.01])
    u = 0.4 + 0.2 * (-1.0) ** np.arange(wave_aa.size)
    model = tmp_path / reduce.LD_MODEL_FILE
    prefetch_ld.write_intensity_file(model, wave_aa, mus, 1.0 - u[:, None] * (1.0 - mus), "test")
    (tmp_path / "Sensitivity_files").mkdir()
    tp_aa = 8300.0 + 39.68 * np.arange(70)

    def tp(x):
        return 1.0 + (x - 8300.0) / 1000.0

    np.savetxt(
        tmp_path / "Sensitivity_files" / "JWST_NIRISS_SOSSo1_throughput.csv",
        np.column_stack([tp_aa, tp(tp_aa)]),
        delimiter=",",
        header="wave,tp",
        comments="",
    )
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst="niriss",
        s4_order=1,
        exotic_ld_grid="custom",
        custom_si_grid=str(model),
        exotic_ld_direc=str(tmp_path),
        minmu=0.1,
        isplots_S4=0,
        verbose=False,
        wave_low=np.array(band_um[0]),
        wave_hi=np.array(band_um[1]),
        nspecchan=1,
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    a, b = band_um[0][0] * 1e4, band_um[1][0] * 1e4
    lo, hi = np.clip(wave_aa - half_aa, a, b), np.clip(wave_aa + half_aa, a, b)
    weight = (hi - lo) * tp(0.5 * (lo + hi))  # exact for a linear throughput
    exact = np.sum(u * weight) / np.sum(weight)
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)  # restored
    assert generate_LD.exotic_ld(meta, spec, log)[0][0, 0] - exact > 0.05  # as shipped: 0.4941 against 0.4351
    ld_repairs.repair_ld_integration()
    assert generate_LD.exotic_ld(meta, spec, log)[0][0, 0] == pytest.approx(exact, abs=1e-9)


@pytest.mark.parametrize(
    ("band_aa", "message"),
    [
        ((0.9985, 1.007), "misses the throughput"),  # given in um
        ((10960.0, 11050.0), "leaves the stellar model"),
    ],
)
def test_a_limb_darkening_band_outside_the_throughput_or_the_model_is_refused(monkeypatch, band_aa, message):
    """The repaired integration refuses a band it would otherwise clip to nothing or extrapolate the model over."""
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)  # restored
    ld_repairs.repair_ld_integration()
    wave_aa = np.arange(8010.0, 10990.0, 20.0)  # model rows to 10970 A, inside the throughput's 8000-12000 A
    mus = np.array([1.0, 0.5])
    star = SimpleNamespace(stellar_wavelengths=wave_aa, stellar_intensities=np.ones((wave_aa.size, mus.size)))
    tp_aa = np.arange(8000.0, 12000.5, 40.0)
    with pytest.raises(ValueError, match=message):
        StellarLimbDarkening._integrate_I_mu(star, list(band_aa), "custom", tp_aa, np.ones(tp_aa.size))


def test_stage4_runs_eureka_with_both_limb_darkening_repairs(tmp_path, monkeypatch):
    """Eureka!'s Stage 4, called by run_stage, finds both limb-darkening repairs installed."""
    from eureka.S4_generate_lightcurves import s4_genLC  # noqa: PLC0415  (Stage 4 itself, imported by run_stage)

    monkeypatch.setattr(generate_LD, "exotic_ld", generate_LD.exotic_ld)  # both restored after the test
    monkeypatch.setattr(StellarLimbDarkening, "_integrate_I_mu", StellarLimbDarkening._integrate_I_mu)

    def installed():
        return (
            getattr(generate_LD.exotic_ld, "own_bands", False),
            getattr(StellarLimbDarkening._integrate_I_mu, "whole_band", False),
        )

    assert installed() == (False, False)
    seen = []
    s = {
        "mode": "SOSS",
        "not_compared": "",
        "exotic_ld_direc": str(tmp_path),
        "feh": 0.0,
        "teff": 5000,
        "logg": 4.5,
        "ld_mode": "JWST_NIRISS_SOSSo1",
        "label": "test_order1",
        "eureka_repairs": False,
    }
    monkeypatch.setattr(s4_genLC, "genlc", lambda *_a, **_k: seen.append(installed()))
    monkeypatch.setattr(reduce, "load_settings", lambda _t, _det: s)
    monkeypatch.setattr(reduce, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(reduce.subprocess, "run", lambda *_a, **_k: None)  # the model prefetch
    monkeypatch.setattr(reduce, "render", lambda *_a: None)
    monkeypatch.setattr(reduce, "check_ld_rows", lambda *_a: None)
    reduce.run_stage("Test-1b", "order1", 4, "sci")
    assert seen == [(True, True)]


def test_a_bin_far_from_every_model_row_is_refused(tmp_path):
    """MPS-ATLAS has no row between 10.02 and 20 um: a bin there would take the 10.02 um limb darkening."""
    rows_um = np.concatenate([np.arange(2.8, 10.03, 0.02), [20.0]])
    model = tmp_path / "model.txt"
    prefetch_ld.write_intensity_file(
        model, rows_um * prefetch_ld.AA_PER_UM, np.array([1.0, 0.5]), np.ones((rows_um.size, 2)), "test"
    )
    np.savetxt(tmp_path / "ok.txt", [[3.995, 4.005], [4.005, 4.015], [9.9, 10.0]])
    reduce.check_ld_rows(model, tmp_path / "ok.txt")  # a narrow bin with no row inside is allowed
    np.savetxt(tmp_path / "far.txt", [[9.9, 10.0], [10.0, 10.2], [10.2, 10.4]])
    with pytest.raises(ValueError, match=r"centred at \[10\.1, 10\.3\] um"):
        reduce.check_ld_rows(model, tmp_path / "far.txt")


LD_DIREC = reduce.load_settings("WASP-166b", "nrs1")["exotic_ld_direc"]


@pytest.mark.skipif(
    not (Path(LD_DIREC) / reduce.LD_GRID).is_dir(),
    reason="the limb-darkening grid files are not on this machine, and the test must not download them",
)
@pytest.mark.parametrize("target", ["WASP-166b", "WASP-15b"])  # WASP-15 lies on a grid plane (6300 K)
def test_the_model_is_exotic_lds_own_trilinear_interpolation(target):
    """The driver's model equals the public constructor's trilinear model, and is not the nearest node."""
    s = reduce.load_settings(target, "nrs1")
    star = (s["feh"], s["teff"], s["logg"])
    wave, mus, intensity = prefetch_ld.interpolated_model(LD_DIREC, reduce.LD_GRID, *star)
    public = StellarLimbDarkening(*star, reduce.LD_GRID, LD_DIREC, interpolate_type="trilinear", verbose=0)
    nearest = StellarLimbDarkening(*star, reduce.LD_GRID, LD_DIREC, interpolate_type="nearest", verbose=0)
    assert np.array_equal(wave, public.stellar_wavelengths)
    assert np.array_equal(mus, public.mus)
    assert np.array_equal(intensity, public.stellar_intensities)
    assert not np.allclose(intensity, nearest.stellar_intensities, rtol=1e-4)


def test_a_host_the_grid_cannot_interpolate_is_refused(tmp_path):
    with pytest.raises(ValueError, match="does not bracket"):
        prefetch_ld.interpolated_model(str(tmp_path), reduce.LD_GRID, 0.0, 20000, 4.5)  # the grid ends at 9000 K
