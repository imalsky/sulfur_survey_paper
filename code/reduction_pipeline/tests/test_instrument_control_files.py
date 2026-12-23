"""NIRCam, MIRI and new-planet control files: the decided recipe renders and loads."""

from pathlib import Path

import compare
import h5py
import numpy as np
import prefetch_ld
import pytest
import reduce
import soss_stage123
import white_fit
import yaml
from astropy.io import fits
from eureka.lib.readECF import MetaClass
from eureka.lib.readEPF import Parameters
from eureka.S2_calibrations.s2_meta import S2MetaClass
from exotic_ld.ld_grids import StellarGrids


def nircam_settings(mode: str) -> dict:
    """Return the settings of a visit of one NIRCam mode: the F322W2 target with that mode's tables."""
    table = reduce.load_targets()["defaults"]
    mode_keys = {k: v for k, v in table[mode].items() if not isinstance(v, dict)}
    return dict(reduce.load_settings("WASP-39b_F322W2", "nrcalong"), mode=mode, **mode_keys, **table[mode]["nrcalong"])


@pytest.mark.parametrize(("mode", "spec_hw", "bg_hw"), [("F322W2", 9, 14), ("F444W", 5, 15)])
def test_nircam_control_files_carry_the_decided_recipe(tmp_path, monkeypatch, mode, spec_hw, bg_hw):
    """Eureka! reads the NIRCam files as the recipe has them (extensive_methods.md "Where a setting comes from")."""
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 3.0, 4.0))
    s = nircam_settings(mode)
    assert (s["template_set"], s["eureka_repairs"], s["start_trim_s"]) == ("nircam", False, 1800)
    meta = {}
    for stage in (1, 2, 3, 4):
        reduce.render(s, stage, tmp_path, tmp_path / f"s{stage}", "sci" if stage == 4 else "")
        meta[stage] = MetaClass(str(tmp_path / f"s{stage}"), f"S{stage}_{s['label']}.ecf")
    assert (meta[1].grouplevel_bg, meta[1].suffix) == (False, "nrcalong_uncal")
    m2 = S2MetaClass(str(tmp_path / "s2"), f"S2_{s['label']}.ecf")
    m2.set_defaults()  # skip_bkg_subtract is left to Eureka!'s default
    assert (m2.skip_flat_field, m2.skip_photom, m2.skip_srctype, m2.skip_bkg_subtract) == (False, True, True, True)
    m3 = meta[3]
    assert (m3.poly_wavelength, m3.bg_row_by_row, m3.record_ypos) == (True, False, True)
    assert (m3.spec_hw, m3.bg_hw, m3.xwindow, m3.ywindow) == (spec_hw, bg_hw, s["xwindow"], s["ywindow"])
    assert (m3.bg_method, m3.bg_thresh, m3.window_len) == ("median", [5, 5], 13)
    assert m3.nfiles >= 1000  # the median frame is made from every file of a visit
    m4 = meta[4]
    assert (m4.exotic_ld_grid, m4.sigma, m4.box_width, m4.maxiters) == ("custom", 5, 5, 20)


@pytest.mark.parametrize("mode", ["F322W2", "F444W"])
def test_nircam_science_bins_lie_inside_the_limb_darkening_throughput(mode):
    """A bin outside the ExoTiC-LD throughput file would take its limb darkening from a band it does not cover."""
    s = nircam_settings(mode)
    path = Path(s["exotic_ld_direc"]) / "Sensitivity_files" / f"{s['ld_mode']}_throughput.csv"
    if not path.exists():
        pytest.skip(f"{path} is not on this machine, and the test must not download it")
    wave_um = np.loadtxt(path, delimiter=",", usecols=0) / prefetch_ld.AA_PER_UM
    lo, hi = reduce.bin_edges(s["sci_bins"])
    assert wave_um.min() <= lo.min()
    assert hi.max() <= wave_um.max()


@pytest.mark.parametrize(
    "target",
    [k for k, v in reduce.load_targets().items() if isinstance(v, dict) and v.get("mode") in ("F322W2", "F444W")],
)
def test_nircam_published_bins_past_the_throughput_are_cut(target):
    """A published bin past the red end of the ExoTiC-LD throughput is cut by the fit band (WASP-107b's runs past)."""
    s = reduce.load_settings(target, "nrcalong")
    path = Path(s["exotic_ld_direc"]) / "Sensitivity_files" / f"{s['ld_mode']}_throughput.csv"
    if not path.exists():
        pytest.skip(f"{path} is not on this machine, and the test must not download it")
    red_end_um = np.loadtxt(path, delimiter=",", usecols=0).max() / prefetch_ld.AA_PER_UM
    lo, hi = reduce.bin_edges(s["pub_file"])
    kept = reduce.in_fit_band(s["fit_band_um"], lo, hi)
    assert hi[kept].max() <= red_end_um + 10.0**-reduce.BIN_EDGE_DECIMALS


def test_miri_control_files_carry_the_decided_recipe(tmp_path, monkeypatch):
    """Eureka! reads the MIRI LRS files as the recipe has them, with the gain file named in the Stage 2 header."""
    s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
    assert (s["template_set"], s["eureka_repairs"], s["start_trim_s"], s["fit_band_um"]) == (
        "miri",
        False,
        1800,
        [5.0, 10.0],
    )
    # one rule on every MIRI visit: no visit has its own trim, ramp, noise or chain setting
    miri = [t for t, v in reduce.load_targets().items() if isinstance(v, dict) and v.get("mode") == "MIRI_LRS"]
    rule = [
        [reduce.load_settings(t, "mirimage")[k] for k in ("start_trim_s", "ramp", "noise_gp", "trace_terms", "nsteps")]
        for t in miri
    ]
    assert rule == [[1800, True, True, True, 16000]] * 5
    gain = tmp_path / "crds" / "references" / "jwst" / "miri" / "jwst_miri_gain_0042.fits"
    gain.parent.mkdir(parents=True)
    fits.PrimaryHDU().writeto(gain)
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    stage2 = tmp_path / "mirimage" / "Stage2" / "S2_test_run1"
    stage2.mkdir(parents=True)
    for k in (1, 2):
        fits.PrimaryHDU(header=fits.Header({"R_GAIN": "crds://jwst_miri_gain_0042.fits"})).writeto(
            stage2 / f"seg{k}_mirimage_calints.fits"
        )
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 5.0, 10.0))
    monkeypatch.setattr(
        reduce,
        "newest_dir",
        lambda _topdir, det, folder, *_a: (
            "mirimage/Stage2/S2_test_run1/" if folder == "Stage2" else f"{det}/{folder}/run/"
        ),
    )
    meta = {}
    for stage in (1, 2, 3, 4):
        reduce.render(s, stage, tmp_path, tmp_path / f"s{stage}", "sci" if stage == 4 else "")
        meta[stage] = MetaClass(str(tmp_path / f"s{stage}"), f"S{stage}_{s['label']}.ecf")
    m1 = meta[1]
    assert (m1.skip_emicorr, m1.emicorr_algorithm, m1.remove_390hz) == (False, "joint", False)  # one 390 Hz step
    assert (m1.skip_firstframe, m1.skip_lastframe, m1.grouplevel_bg, m1.suffix) == (
        False,
        False,
        False,
        "mirimage_uncal",
    )
    assert (m1.jump_rejection_threshold, m1.minimum_sigclip_groups) == (7.0, s["min_file_integrations"])
    assert (meta[2].skip_flat_field, meta[2].skip_photom, meta[2].skip_srctype) == (False, True, False)
    m3 = meta[3]
    assert (m3.gainfile, m3.spec_hw, m3.bg_hw, m3.window_len, m3.p7thresh) == (str(gain), 5, 11, 7, 10)
    assert (m3.xwindow, m3.ywindow, m3.nfiles) == ([11, 60], [140, 393], 100)
    assert not hasattr(m3, "gain")  # the baseline's scalar gain is gone
    m4 = meta[4]
    assert (m4.exotic_ld_grid, m4.sigma, m4.mad_sigma, m4.wave_min, m4.wave_max) == ("custom", 5, 7, 5.0, 10.0)

    # two Stage 2 files that name different gain files are refused
    fits.PrimaryHDU(header=fits.Header({"R_GAIN": "crds://jwst_miri_gain_0008.fits"})).writeto(
        stage2 / "seg3_mirimage_calints.fits"
    )
    with pytest.raises(ValueError, match="name the gain files"):
        reduce.render(s, 3, tmp_path, tmp_path / "s3")


def test_a_stage1_file_too_short_to_clip_across_integrations_is_refused(tmp_path):
    """Below min_file_integrations jwst's jump step falls back to the two-point difference: the file is refused."""
    paths = []
    for k, (start, end) in enumerate(((1, 200), (201, 300), (301, 399))):
        paths.append(str(tmp_path / f"seg{k}_mirimage_uncal.fits"))
        fits.PrimaryHDU(header=fits.Header({"INTSTART": start, "INTEND": end})).writeto(paths[-1])
    minimum = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")["min_file_integrations"]
    reduce.check_segment_lengths(paths[:2], minimum)  # 200 and 100 integrations
    with pytest.raises(ValueError, match=f"holds 99 integrations, fewer than min_file_integrations = {minimum}"):
        reduce.check_segment_lengths(paths, minimum)
    reduce.check_segment_lengths(paths, reduce.load_settings("WASP-15b", "nrs1")["min_file_integrations"])
    with pytest.raises(FileNotFoundError, match="no uncal file"):
        reduce.check_segment_lengths([], minimum)


def test_the_miri_start_trim_removes_the_first_30_minutes(tmp_path, monkeypatch):
    """At the cadence of WASP-39b 2783/1 (16.065 s, measured on its light curve) 30 minutes hold 113 integrations."""
    cadence_s = 16.06496
    lc = tmp_path / "lc.h5"
    with h5py.File(lc, "w") as f:
        f["time"] = 60000.0 + np.arange(1779) * cadence_s / reduce.SECONDS_PER_DAY
    monkeypatch.setattr(reduce, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    s = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")
    fit = {
        "orbit_ptype": "'fixed'",
        "time_offset": 60000.0,
        "t0_rel": 0.5,
        "t0_lo": 0,
        "t0_hi": 10,
        "inc_value": 87.0,
        "inc_lo": 0,
        "inc_hi": 90,
        "a_value": 11.0,
        "a_lo": 1,
        "a_hi": 100,
        "rp_start": 0.146,
        "rp_ptype": "'free'",
        "ramp": None,
    }
    ecf_dir = reduce.render_s5(s, tmp_path, "sci", "white", [0], fit, [])
    ecf = (ecf_dir / f"S5_{s['label']}.ecf").read_text()
    assert "manual_clip     [[0, 113]]" in ecf
    assert "lsq_tol         1e-8" in ecf  # the converged start of the MIRI fits (notes.md "MIRI pilot")


# The first integration (BMJD_TDB), cadence (s) and integration count of each visit of the planets added by the
# sulfur rule (WASP-107b, GJ 3470b) and of HAT-P-1b: records/planet_selection/visit_plan/visits.csv columns
# exp_start_bjd_tdb less 2400000.5, cadence_s and nints. HAT-P-1b, which that table does not list: manifest.csv's
# visit start (MJD UTC, minutes from BMJD_TDB, close enough here) and Ashtari et al. 2026 Sec. 2.1 (1336
# integrations over 6.7 h).
NEW_PLANET_VISITS = {
    "HAT-P-1b": (60632.53654, 18.05, 1336),
    "WASP-107b_G395H": (60118.28090, 18.962, 1230),
    "WASP-107b_F322W2": (59958.08215, 20.221, 1293),
    "WASP-107b_F444W": (60129.73617, 41.768, 625),
    "WASP-107b_MIRI_LRS": (59963.76971, 6.521, 4546),
    "WASP-107b_SOSS": (60106.84498, 32.984, 678),
    "GJ3470b_F322W2": (59883.61985, 12.141, 1681),
    "GJ3470b_F444W": (59886.95924, 20.221, 1009),
}


def test_every_visit_of_the_new_planets_is_rendered_below():
    table = reduce.load_targets()
    found = {
        k
        for k, v in table.items()
        if k not in ("defaults", "excluded") and v.get("planet", k) in ("HAT-P-1b", "WASP-107b", "GJ3470b")
    }
    assert found == set(NEW_PLANET_VISITS)


@pytest.mark.parametrize("target", sorted(NEW_PLANET_VISITS))
def test_a_new_planet_visit_loads_and_renders_stages_1_to_5(tmp_path, monkeypatch, target):
    """Every setting of the visit is present and fills its mode's templates; its events fall inside the visit."""
    start, cadence_s, nints = NEW_PLANET_VISITS[target]
    time = start + np.arange(nints) * cadence_s / reduce.SECONDS_PER_DAY
    lc = tmp_path / "lc.h5"
    with h5py.File(lc, "w") as f:
        f["time"], f["flux_white"] = time, np.ones(nints)
    monkeypatch.setenv("CRDS_PATH", str(tmp_path / "crds"))
    monkeypatch.setattr(reduce, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(white_fit, "lc_file", lambda *_a: str(lc))
    monkeypatch.setattr(reduce, "newest_dir", lambda _topdir, det, folder, *_a: f"{det}/{folder}/run/")
    monkeypatch.setattr(reduce, "stage3_record", lambda _run: {"masked_columns": []})
    monkeypatch.setattr(reduce, "stage1_gain_file", lambda _dir: str(tmp_path / "gain.fits"))
    monkeypatch.setattr(reduce, "write_bins", lambda *_a: ("bins.txt", 3.0, 4.0))
    columns = np.arange(2048)  # a published mask is matched to the Stage 3 columns' wavelengths
    monkeypatch.setattr(reduce, "stage3_columns", lambda *_a: (columns, np.linspace(0.6, 2.9, columns.size)))
    table = reduce.load_targets()
    missing = []
    if table[target]["mode"] == "SOSS":  # Stages 1-3 of both orders: exoTEDRF's first-pass configuration
        v = soss_stage123.visit_settings(table, target)
        baseline = soss_stage123.baseline_integrations(v, time, time + cadence_s / reduce.SECONDS_PER_DAY)
        products = {"soss_timeseries": None, "outlier_maps": None, "centroids": None}
        monkeypatch.setattr(soss_stage123, "subarray_rows", lambda _folder: (1793, 256))
        values = soss_stage123.yaml_values(
            v, tmp_path / "uncal", baseline, products, soss_stage123.PAPER / v["soss_background_file"]
        )
        text = soss_stage123.render_yaml(values, tmp_path / "run_DMS.yaml").read_text()
        assert "$" not in text
        assert yaml.safe_load(text)["st_teff"] == v["teff"]
    for det in reduce.detectors(target):
        s = reduce.load_settings(target, det)
        # the limb-darkening grid brackets the host, checked as prefetch_ld.py does, from the grid's index alone
        star = StellarGrids(
            s["feh"],
            int(s["teff"]),
            s["logg"],
            reduce.LD_GRID,
            str(tmp_path),
            prefetch_ld.REMOTE,
            prefetch_ld.DATA_VERSION,
            prefetch_ld.INTERPOLATION,
            0,
        )
        assert star._get_surrounding_grid_cuboid() is not None
        grids = [s["sci_bins"]] + ([] if s["not_compared"] else [s["pub_file"]])
        for grid in grids:  # each grid keeps enough bins inside the fit band for the pass bar
            if "published_spectra/raw/" in grid and not Path(grid).exists():  # raw/ is not in git
                missing.append(grid)
                continue
            lo, hi = reduce.bin_edges(grid)
            assert reduce.in_fit_band(s["fit_band_um"], lo, hi).sum() >= compare.MIN_BINS_FOR_SLOPE
        stages = [4] if s["mode"] == "SOSS" else [1, 2, 3, 4]
        for stage in stages:
            ecf_dir = tmp_path / det / f"s{stage}"
            reduce.render(s, stage, tmp_path, ecf_dir, "sci" if stage == 4 else "")
            assert "$" not in (ecf_dir / f"S{stage}_{s['label']}.ecf").read_text()
            MetaClass(str(ecf_dir), f"S{stage}_{s['label']}.ecf")
        fit, sizes = white_fit.white_start(s, tmp_path)
        ramp = {"r1": reduce.RAMP_RATE_START} if s["ramp"] else None
        white = reduce.render_s5(s, tmp_path, "sci", "white", [0], dict(fit, ramp=ramp), sizes)
        baseline_rec = {"ramp": s["ramp"], "source": s["ramp_source"]} | {k: s[k] for k in reduce.WHITE_BASELINE_KEYS}
        if s["ramp"]:
            baseline_rec.update(r0=1e-3, r1=30.0)
        orbit = {
            "detectors": {
                det: {
                    "time_offset": fit["time_offset"],
                    "t0_bmjd": fit["t0_rel"] + fit["time_offset"],
                    "a_rs": s["a_rs"],
                    "inc": s["inc"],
                    "rp": s["rp_rs"],
                    "steps": sizes,
                    "baseline": baseline_rec,
                }
            }
        }
        channel = reduce.render_s5(s, tmp_path, "sci", "sci/chunk00", [], reduce.channel_fit(s, orbit), sizes)
        for ecf_dir in (white, channel):
            ecf = (ecf_dir / f"S5_{s['label']}.ecf").read_text()
            assert "$" not in ecf
            assert "$" not in (ecf_dir / "S5_fit_par.epf").read_text()
            meta = MetaClass(str(ecf_dir), f"S5_{s['label']}.ecf")
            assert ("expramp" in meta.run_myfuncs) == s["ramp"]
            Parameters(str(ecf_dir), "S5_fit_par.epf")
            n_trim = int(np.count_nonzero(time - time[0] < s["start_trim_s"] / reduce.SECONDS_PER_DAY))
            clips = [[0, n_trim]] if n_trim else []
            clips += [
                [e["first_integration"], e["first_integration"] + e["n_removed"]] for e in s["removed_integrations"]
            ]
            for w in s["spot_windows"]:
                inside = np.flatnonzero((time >= w["start_bmjd"]) & (time <= w["end_bmjd"]))
                clips.append([int(inside[0]), int(inside[-1]) + 1])
            assert (meta.manual_clip or []) == clips
    if missing:  # everything else above was still checked
        pytest.skip(f"bin grids under data/published_spectra/raw/ not on this machine: {missing}")
