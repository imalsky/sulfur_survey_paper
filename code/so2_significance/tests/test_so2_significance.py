"""Known answers for the SO2 significance: the papers' own conversions, and integrals done by brute force."""

import json
from pathlib import Path

import numpy as np
import pytest
import run_survey
from atmosphere import TransitModel, _bin_weights, guillot_temperature
from gas_removal import Likelihood, sigma_from_ln_b
from scipy.special import logsumexp


@pytest.mark.parametrize(
    ("ln_b", "sigma"),
    [(537.7, 32.9), (374.3, 27.5), (24.6, 7.3), (173.9, 18.8), (209.8, 20.6), (348.9, 26.5), (10.68, 5.0), (9.7, 4.8)],
)
def test_conversion_gives_the_published_sigma(ln_b, sigma):
    # Table 4 of Rustamkulov et al. 2023, and SO2 in Extended Data Table 3 of Alderson et al. 2023
    assert sigma_from_ln_b(ln_b) == pytest.approx(sigma, abs=0.06)


def test_no_sigma_when_the_gas_is_not_favoured():
    assert sigma_from_ln_b(-0.5) is None


def test_offset_integral_matches_brute_force():
    rng = np.random.default_rng(3)
    n, group = 12, np.array(["a"] * 5 + ["b"] * 7)
    correlation = np.eye(n)
    correlation[5:, 5:] += 0.3 * (1 - np.eye(7))
    sigma = rng.uniform(40e-6, 90e-6, n)
    model = np.full(n, 0.01)
    depth = model + rng.normal(0, sigma) + 500e-6 * (group == "b")  # close to the prior's edge, so the edge counts
    observations = {"depth": depth, "sigma": sigma, "group": group, "correlation": correlation}
    likelihood = Likelihood(observations, "a", (-600, 600))
    covariance = sigma[:, None] * correlation * sigma
    offsets = np.linspace(-600e-6, 600e-6, 20001)
    r = (depth - model)[:, None] - offsets * (group == "b")[:, None]
    ln_l = -0.5 * (r * np.linalg.solve(covariance, r)).sum(0) - 0.5 * np.linalg.slogdet(2 * np.pi * covariance)[1]
    assert likelihood(model)[0] == pytest.approx(logsumexp(ln_l) - np.log(offsets.size), abs=1e-3)


def test_temperature_limits():
    p = np.array([1e-8, 10.0])
    top = guillot_temperature(p, 1500.0, 0.0, -2.0, 0.0, 1000.0)[0]
    assert top == pytest.approx(1500.0 * (0.75 * 0.25 * (2 / 3 + 1 / np.sqrt(3))) ** 0.25, rel=1e-4)
    deep = guillot_temperature(p, 0.0, 300.0, 0.0, 0.0, 1000.0)[1]
    assert deep == pytest.approx(300.0 * (0.75 * (1e4 + 2 / 3)) ** 0.25, rel=1e-6)


def test_bins_average_by_overlap():
    wl = np.array([4.0, 3.0, 2.0, 1.0])  # descending, as petitRADTRANS gives them
    weights = _bin_weights(wl, np.array([1.5, 1.5]), np.array([3.5, 2.0]))
    assert weights @ wl == pytest.approx([2.5, 2.0])


def test_free_gases_fill_up_with_hydrogen_and_helium():
    model = TransitModel.__new__(TransitModel)  # without the opacities, which need petitRADTRANS
    model.p_bar, model.gases = np.array([1e-3, 1.0]), ["H2O", "CO2", "SO2"]
    model.molar_mass = {"H2O": 18.0, "CO2": 44.0, "SO2": 64.0, "H2": 2.0, "He": 4.0}
    temperature, vmr, mmw = model.free_atmosphere({"H2O": 0.1, "SO2": 0.1}, 900.0)
    assert temperature == pytest.approx([900.0, 900.0])
    assert sum(vmr.values()) == pytest.approx([1.0, 1.0])
    assert vmr["CO2"] == pytest.approx([0.0, 0.0])
    assert mmw == pytest.approx([1.8 + 6.4 + 0.8 * (2 + 2 * (1 - 0.8547))] * 2)
    assert model.free_atmosphere({"H2O": 0.6, "SO2": 0.4}, 900.0) is None


def test_the_table_leaves_out_a_result_of_an_older_spectrum(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(run_survey, "OUT", tmp_path)
    monkeypatch.setattr(run_survey, "fingerprint", lambda run, chemistry: f"{run.name} {chemistry}")
    fits = {"with_SO2": {"best_chi2": 1.0, "posterior_16_50_84": {"log_so2": [-6, -5, -4]}}}
    fits["without_SO2"] = {"best_chi2": 9.0}
    cases = [(tmp_path / "a", "equilibrium"), (tmp_path / "a", "free")]
    for (run, chemistry), made_from in zip(cases, ("a equilibrium", "older"), strict=True):
        (run / chemistry).mkdir(parents=True)
        result = {"run": "a", "chemistry": chemistry, "ln_b": 3.0, "sigma": 2.9, "n_bins": 5, "fits": fits}
        (run / chemistry / "result.json").write_text(json.dumps(result | {"fingerprint": made_from}))
    run_survey.write_table(cases)
    lines = (tmp_path / "so2_significance.csv").read_text().splitlines()
    assert [line.split(",")[:2] for line in lines[1:]] == [["a", "equilibrium"]]


def test_a_run_fitted_on_older_errors_waits(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(run_survey, "RETRIEVAL", tmp_path)
    run, data = tmp_path / "run", tmp_path / "data/survey/planet"
    run.mkdir()
    data.mkdir(parents=True)
    (run / "config.json").write_text('{"obs_dir": "/elsewhere/data/survey/planet", "obs_correlation": "c.npz"}')
    bins = {"wl_lo": np.array([1.0, 2.0]), "wl_hi": np.array([2.0, 3.0]), "correlation": np.eye(2)}
    np.savez(run / "observations.npz", **bins, sigma=np.array([1e-4, 2e-4]))
    np.savez(data / "c.npz", **bins, sigma=np.array([1e-4, 2e-4]) * (1 + 1e-9))
    assert run_survey.has_present_errors(run)
    np.savez(data / "c.npz", **bins, sigma=np.array([1e-4, 2.1e-4]))
    assert not run_survey.has_present_errors(run)
