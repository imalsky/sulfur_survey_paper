"""The correlation of a detector's bins, measured from the residuals of their light-curve fits."""

import numpy as np
import pandas as pd
import pytest
import shared_noise
from astropy.table import Table

N_BINS, N_TIMES = 24, 4000


def expected(shared, local, decay_bins):
    """Return the smooth form with 1 on the diagonal."""
    distance = np.abs(np.subtract.outer(np.arange(N_BINS), np.arange(N_BINS)))
    matrix = shared + local * np.exp(-distance / decay_bins)
    np.fill_diagonal(matrix, 1.0)
    return matrix


def test_known_shared_noise_comes_back_from_residuals_with_clipped_points():
    """Residuals drawn from a matrix of the smooth form, in bins of different errors, give that matrix back."""
    true = expected(0.3, 0.2, 4)
    rng = np.random.default_rng(3)
    residuals = (
        np.linalg.cholesky(true) @ rng.standard_normal((N_BINS, N_TIMES)) * np.geomspace(1e-4, 1e-2, N_BINS)[:, None]
    )
    residuals[rng.random(residuals.shape) < 0.02] = np.nan
    noise = shared_noise.smooth(shared_noise.residual_correlation(residuals))
    assert np.abs(noise.matrix - true).max() < 0.03  # the sampling error of one pair is 0.016
    white = shared_noise.smooth(shared_noise.residual_correlation(rng.standard_normal((N_BINS, N_TIMES))))
    assert np.abs(white.matrix - np.eye(N_BINS)).max() < 0.03


@pytest.fixture
def reduction(tmp_path, monkeypatch):
    """Write a spectrum of three bins and their Stage 5 tables, one bin in a chunk of its own."""
    monkeypatch.setattr(shared_noise, "topdir_of", lambda _t: tmp_path)
    monkeypatch.setattr(shared_noise, "load_settings", lambda _t, _d: {"mode": "M"})
    wave = np.array([3.05, 3.15, 3.25])
    bins = pd.DataFrame({
        "wave": wave, "wave_low": wave - 0.05, "wave_hig": wave + 0.05,
        "rp/rs": 0.1, "rp/rs_err_low": 1e-4, "rp/rs_err_hih": 1e-4,
    })  # fmt: skip
    (tmp_path / "spectrum").mkdir()
    bins.to_csv(tmp_path / "spectrum/M_D_R100.csv")
    residuals = np.random.default_rng(0).standard_normal((3, 50))
    residuals[1] += residuals[0]
    for k, folder in enumerate(("chunk0", "chunk0", "chunk1")):
        out = tmp_path / "d/Stage5_sci" / folder / "S5_run" / "ap5_bg11"
        out.mkdir(parents=True, exist_ok=True)
        table = Table({"wavelength": np.full(50, wave[k]), "residuals": residuals[k]})
        table.write(out / f"S5_x_Table_Save_ch{k}.txt", format="ascii.ecsv")
    return tmp_path


def test_the_matrix_is_written_beside_the_spectrum_it_belongs_to(reduction):
    """The file repeats the spectrum's columns, by which the spec builder knows the two belong together."""
    noise = shared_noise.write_correlation("T", "d")
    ours = np.loadtxt(reduction / "spectrum/M_D_R100.csv", delimiter=",", skiprows=1)
    table = np.loadtxt(reduction / "spectrum/M_D_R100_correlation.csv", delimiter=",", skiprows=1)
    assert np.array_equal(table[:, :7], ours)
    assert table[:, 7:] == pytest.approx(noise.matrix, abs=1e-6)


def test_fits_that_are_not_of_the_spectrum_are_refused(reduction):
    """A missing bin, a second fit of a bin and a bin at another wavelength each stop the step."""
    first = reduction / "d/Stage5_sci/chunk0/S5_run/ap5_bg11/S5_x_Table_Save_ch0.txt"
    text = first.read_text()
    first.write_text(text.replace("3.05", "3.06"))
    with pytest.raises(RuntimeError, match=r"centred on 3\.06 um"):
        shared_noise.write_correlation("T", "d")
    first.unlink()
    with pytest.raises(RuntimeError, match=r"channels \[1, 2\] for a spectrum of 3 bins"):
        shared_noise.write_correlation("T", "d")
    first.write_text(text)
    first.with_name("S5_y_Table_Save_ch0.txt").write_text(text)
    with pytest.raises(RuntimeError, match="two fits of channel 0"):
        shared_noise.write_correlation("T", "d")
