"""Bin grids: constant-R edges, float32 membership, masked columns, and the fit band."""

import json

import compare
import h5py
import numpy as np
import pandas as pd
import pytest
import reduce
from driver_helpers import KEPT, N_INT, REVISION, fake_stage5, stage3


def test_constant_r_bins():
    lo, hi = reduce.bin_edges("R100:2.88:5.17")
    assert np.allclose(0.5 * (lo + hi) / (hi - lo), 100.0)
    assert lo[0] == 2.88
    assert hi[-1] <= 5.17 < hi[-1] * reduce.CONSTANT_R_RATIO
    assert np.allclose(lo[1:], hi[:-1])


def test_bin_membership_is_decided_in_float32_as_eureka_does(tmp_path):
    # A column stored as float32(3.3) is 3.29999995 um in float64: Eureka!'s Stage 4 puts it in the bin from 3.3,
    # so that bin keeps a usable column when the other one (3.35 um) is masked
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    spec = tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5"
    with h5py.File(spec, "a") as f:
        f["x"], f["wave_1d"] = np.arange(600, 603), np.array([3.25, 3.3, 3.35], dtype=np.float32)
    grid = tmp_path / "grid.txt"
    np.savetxt(grid, [[3.25, 0.1], [3.35, 0.1]])
    s = {
        "detector": "nrs1",
        "sci_bins": str(grid),
        "stage3_revision": REVISION,
        "fit_band_um": [],
        "masked_wavelengths_um": [],
    }
    path, _, _ = reduce.write_bins(s, tmp_path, "sci", [602])
    assert np.allclose(np.loadtxt(path), [[3.2, 3.3], [3.3, 3.4]])


def test_a_bin_with_every_column_masked_is_refused(tmp_path):
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    spec = tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5"
    with h5py.File(spec, "a") as f:
        f["x"], f["wave_1d"] = np.arange(600, 700), np.linspace(3.0, 3.99, 100)
    s = {
        "detector": "nrs1",
        "sci_bins": "R100:3.2:3.6",
        "stage3_revision": REVISION,
        "fit_band_um": [],
        "masked_wavelengths_um": [],
    }
    path, lo, hi = reduce.write_bins(s, tmp_path, "sci", [640, 641])
    assert (lo, hi) == pytest.approx((3.2, 3.2 * reduce.CONSTANT_R_RATIO**11))
    inside_first_bin = [
        int(x)
        for x in 600
        + np.flatnonzero(
            (np.linspace(3.0, 3.99, 100) >= 3.2) & (np.linspace(3.0, 3.99, 100) < 3.2 * reduce.CONSTANT_R_RATIO)
        )
    ]
    with pytest.raises(ValueError, match="is masked"):
        reduce.write_bins(s, tmp_path, "sci", inside_first_bin)
    narrow = tmp_path / "narrow.txt"
    np.savetxt(narrow, [[3.015, 0.01], [3.025, 0.004]])  # the second bin lies between two columns
    with pytest.raises(ValueError, match="hold no detector column"):
        reduce.write_bins(dict(s, sci_bins=str(narrow)), tmp_path, "sci", [])

    # a published mask drops a bin it covers whole and keeps one it covers in part, on either grid
    in_first = np.linspace(3.0, 3.99, 100)[np.array(inside_first_bin) - 600]
    one_and_a_half = [[float(in_first.min()), float(in_first.max()) + 0.015]]
    masked_settings = dict(s, masked_wavelengths_um=one_and_a_half)
    path, lo, hi = reduce.write_bins(masked_settings, tmp_path, "sci", [])
    assert lo == pytest.approx(3.2 * reduce.CONSTANT_R_RATIO)
    assert len(np.loadtxt(path)) == 10
    # Eureka! 1.4 cannot read a grid of one bin, and a grid of none has no white-light band
    for keep, mask_top in ((1, float(np.loadtxt(path)[-1, 0]) - 1e-4), (0, 9.0)):
        with pytest.raises(ValueError, match=f"{keep} bins remain"):
            reduce.write_bins(dict(s, masked_wavelengths_um=[[3.0, mask_top]]), tmp_path, "sci", [])
    # a science grid with a gap is written as it is: each bin's limb darkening is its own (repair_ld_bands)
    gapped = tmp_path / "gapped.txt"
    np.savetxt(gapped, [[3.25, 0.1], [3.35, 0.1], [3.55, 0.1]])
    path, _, _ = reduce.write_bins(dict(s, sci_bins=str(gapped)), tmp_path, "sci", [])
    assert np.allclose(np.loadtxt(path), [[3.2, 3.3], [3.3, 3.4], [3.5, 3.6]])
    # centres and widths that miss a shared edge by one rounding step are one contiguous grid: the first bin ends at
    # 3.2999996 um (written 3.300000) and the second starts at 3.3000006 um (written 3.300001)
    touching = tmp_path / "touching.txt"
    np.savetxt(touching, [[3.2499996, 0.1], [3.3500003, 0.0999994], [3.45, 0.1]], fmt="%.7f")
    path, _, _ = reduce.write_bins(dict(s, sci_bins=str(touching)), tmp_path, "sci", [])
    written = np.loadtxt(path)
    assert np.array_equal(written[1:, 0], written[:-1, 1])


def test_a_published_bin_the_mask_removed_is_refused_unless_excluded():
    """The pass bar refuses a published bin in the fit band that the mask left without a fit, unless it is listed."""
    s = {
        "detector": "order1",
        "fit_band_um": [1.0, 2.0],
        "masked_wavelengths_um": [[1.50, 1.52]],
        "pass_bar_excluded_um": [],
    }
    removed, elsewhere, outside = [1.505, 1.515], [1.70, 1.71], [2.10, 2.11]
    compare.check_masked_bins("T", s, [elsewhere, outside])  # missing for other reasons: reported, not refused
    with pytest.raises(ValueError, match=r"published bins \[\[1\.505, 1\.515\]\]"):
        compare.check_masked_bins("T", s, [removed, elsewhere])
    compare.check_masked_bins("T", dict(s, pass_bar_excluded_um=[[1.50, 1.52]]), [removed, elsewhere])


def test_the_fit_band_cuts_both_grids_and_the_pass_bar(tmp_path):
    """MIRI LRS bins past 10 um are cut from both grids, and the pass bar reads only 5.0-10.0 um."""
    band = reduce.load_settings("WASP-39b_MIRI_LRS", "mirimage")["fit_band_um"]
    lo = 5.0 + 0.25 * np.arange(28)  # the baseline paper's bins, 5-12 um
    hi = lo + 0.25
    stage3(tmp_path, "nrs1", np.ones(N_INT))
    with h5py.File(tmp_path / "nrs1" / "Stage3" / "S3_test_run1" / "ap4_bg8" / "S3_test_SpecData.h5", "a") as f:
        f["x"], f["wave_1d"] = np.arange(140, 394), np.linspace(4.9, 12.1, 254)
    grid = tmp_path / "grid.csv"
    pd.DataFrame({"wave_low": lo, "wave_hig": hi}).to_csv(grid)
    s = {
        "detector": "nrs1",
        "sci_bins": str(grid),
        "pub_file": str(grid),
        "stage3_revision": REVISION,
        "fit_band_um": band,
        "masked_wavelengths_um": [],
    }
    for variant in ("sci", "pub"):
        path, wave_min, wave_max = reduce.write_bins(s, tmp_path, variant, [])
        assert (len(np.loadtxt(path)), wave_min, wave_max) == (20, 5.0, 10.0)
    assert len(np.loadtxt(reduce.write_bins(dict(s, fit_band_um=[]), tmp_path, "sci", [])[0])) == 28
    with pytest.raises(ValueError, match="must be"):
        reduce.write_bins(dict(s, fit_band_um=[10.0, 5.0]), tmp_path, "sci", [])

    # the published spectrum drops by 1100 ppm past 10 um with small errors, as the WASP-39b one does; ours does not
    rng = np.random.default_rng(7)
    rp_pub, err = np.full(28, 0.146), np.full(28, 4e-4)
    rp_pub[lo >= 10.0] = np.sqrt(0.146**2 - 1100e-6)
    pd.DataFrame({"wave_low": lo, "wave_hig": hi, "rp/rs": rp_pub, "rp/rs_err_low": err, "rp/rs_err_hih": err}).to_csv(
        tmp_path / "pub.csv"
    )
    (tmp_path / "orbit.json").write_text(json.dumps({"detectors": {}}))
    depth = 0.146**2 + 0.3 * 2 * 0.146 * err * rng.standard_normal(28)
    fake_stage5(tmp_path, "pub", np.sqrt(depth), err, lo, hi, rng)
    fits = compare.fitted_rp(tmp_path, "nrs1", "pub", 50, KEPT)
    assert compare.group_bar(fits, "nrs1", str(tmp_path / "pub.csv"), [])["pass"] is False
    g = compare.group_bar(fits, "nrs1", str(tmp_path / "pub.csv"), band)
    assert g["pass"] is True
    assert g["n_bins"] == 20
    assert g["published_bins_not_compared_um"] == [[float(a), float(b)] for a, b in zip(lo[20:], hi[20:])]
