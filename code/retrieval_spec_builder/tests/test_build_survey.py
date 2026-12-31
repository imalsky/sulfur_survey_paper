"""Tests of the spec builder's own rules: the overlap cut, the accepted-reduction gate and what a refusal writes."""

import json
import re
import subprocess
from collections.abc import Callable
from pathlib import Path
from typing import Any

import build_survey as b
import error_correlation
import numpy as np
import planets
import pytest
import uv
from astropy.io import fits  # type: ignore[import-not-found,unused-ignore]  # astropy is not in the lint env

# The pass bar's checks, as the driver's compare.py names them, read before any test points b.DRIVER elsewhere.
_CHECKS_BLOCK = (b.DRIVER / "compare.py").read_text().split("checks = {")[1].split("}")[0]
DRIVER_CHECKS = set(re.findall(r'"([^"]+)":', _CHECKS_BLOCK))

Survey = tuple[b.Planet, tuple[b.Table, b.Table, b.Table, b.Table], Path, Path]  # + repo, record


def product(group: str, edges: list[float], err: float) -> b.Product:
    lo, hi = np.array(edges[:-1], float), np.array(edges[1:], float)
    return [group, "visit", (0.5 * (lo + hi), lo, hi, np.full(lo.size, 0.01), np.full(lo.size, err)), group + ".csv"]


def with_gap(group: str, edges: list[float], err: float, gap: int) -> b.Product:
    d = product(group, edges, err)
    keep = np.array([i != gap for i in range(len(edges) - 1)])
    d[2] = tuple(x[keep] for x in d[2])
    return d


def bins(data: list[b.Product]) -> list[tuple[str, float, float]]:
    return [(b._mode_of(d[0]), lo, hi) for d in data for lo, hi in zip(d[2][1], d[2][2], strict=True)]


def touches_other_mode(one: tuple[str, float, float], every: list[tuple[str, float, float]]) -> bool:
    return any(m != one[0] and min(hi, one[2]) - max(lo, one[1]) > b.EDGE_TOL for m, lo, hi in every)


OVERLAP_CASES: dict[str, list[b.Product]] = {
    # the precise mode has a gap at 2.533-2.553 um: the other mode's bin inside the gap must stay
    "gap": [
        with_gap("NIRISS", [2.40, 2.50, 2.533, 2.553, 2.60], 1e-4, gap=2),
        product("PRISM", [2.45, 2.534, 2.552, 2.62], 3e-4),
    ],
    # the first cut empties F322W2 before it is compared with NRS2
    "emptied": [
        product("F322W2", [2.95, 3.05, 3.15], 3e-4),
        product("NRS1", [2.9, 3.0, 3.1, 3.2], 1e-4),
        product("NRS2", [3.95, 4.05, 4.15], 1e-4),
    ],
    # two bins overlap by 0.03 um and neither centre is inside the shared range
    "partial": [product("NRS1", [3.05, 3.15, 3.25], 1e-4), product("F322W2", [3.22, 3.32, 3.42], 3e-4)],
}


@pytest.mark.parametrize("case", OVERLAP_CASES)
def test_overlap_rule_cuts_every_shared_bin_and_nothing_else(case: str) -> None:
    data = OVERLAP_CASES[case]
    before = bins(data)
    b.overlap_rule(data)
    after = bins(data)
    assert not any(touches_other_mode(one, after) for one in after)
    assert all(one in after for one in before if not touches_other_mode(one, before))
    assert len(after) < len(before)


def write_product(path: Path, edges: list[float], err: float = 1e-4) -> None:
    lo, hi = np.array(edges[:-1]), np.array(edges[1:])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(b._csv_text(0.5 * (lo + hi), lo, hi, np.full(lo.size, 0.01), np.full(lo.size, err)))


def write_correlation(spectrum: Path, correlation: float | b.FloatArray) -> None:
    """Write the matrix file of a spectrum; a number is the correlation between any two of its bins."""
    header, *rows = spectrum.read_text().splitlines()
    n = len(rows)
    matrix = np.where(np.eye(n, dtype=bool), 1.0, correlation)
    lines = [header + "".join(f",r{k}" for k in range(n))]
    lines += [row + "".join(f",{x}" for x in line) for row, line in zip(rows, matrix, strict=True)]
    spectrum.with_name(f"{spectrum.stem}_correlation.csv").write_text("\n".join(lines) + "\n")


@pytest.fixture
def survey(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Survey:
    """Build a one-planet survey in a temporary folder: an accepted in-house G395M spectrum and a published MIRI one."""
    repo, reduced, driver = tmp_path / "repo", tmp_path / "reduced", tmp_path / "driver"
    driver.mkdir()
    (driver / "reduce.py").write_text(
        "def revision_of(target):\n    return 7\ndef held_revisions_of(target):\n    return [5]\n"
    )
    write_product(reduced / "Planet/spectrum/G395M_NRS1_R100.csv", [3.0, 3.1, 3.2, 3.3])
    write_correlation(reduced / "Planet/spectrum/G395M_NRS1_R100.csv", 0.2)
    record = reduced / "Planet/compare.json"
    groups = {"nrs1": {"checks": dict.fromkeys(b.PASS_BAR_CHECKS, True)}}
    accepted = {"pass_all": True, "science_files": ["G395M_NRS1_R100.csv"], "stage3_revision": 7, "groups": groups}
    record.write_text(json.dumps(accepted))
    (reduced / b.ACCEPTED_FAILURES).write_text("target,detector,check,explanation,reason,commit\n")
    write_product(repo / "data/miri_source.csv", [9.0, 9.4, 9.8, 10.2, 10.6])
    (repo / "runs/survey").mkdir(parents=True)
    for name, value in (("REPO", repo), ("REDUCED", reduced), ("DRIVER", driver)):
        monkeypatch.setattr(b, name, value)
    monkeypatch.setattr(uv, "muscles_text", lambda _path, _teff: "uv\n")
    monkeypatch.setattr(b, "_muscles_file", lambda u: u["file_path"])
    planet = {
        "case": "planet",
        "spec": "planet_all",
        "label": "Planet",
        "pl_name": "Planet b",
        "host": "Planet",
        "mie": ("MgSiO3_amorph_sol-gel", "the default"),
        "products": [
            ("G395M", "v1", "G395M_NRS1_R100.csv", ("inhouse", "Planet/G395M_NRS1")),
            ("MIRI", "v2", "MIRI_LRS.csv", ("csv", "data/miri_source.csv")),
        ],
    }
    tables = (
        {
            "Planet b": {
                "st_rad": "1.0",
                "st_teff": "5000",
                "st_logg": "4.5",
                "st_tefferr1": "50",
                "st_tefferr2": "-50",
            }
        },
        {"Planet b": {"mass_mjup": "0.3", "frac_err": "0.05", "reference": "a paper"}},
        {"Planet b": {"ratdor": "10.0", "reference": "a paper"}},
        {
            "Planet": {
                "file_path": "none",
                "own_or_nearest": "own",
                "muscles_teff_K": "5000",
                "muscles_star": "a star",
            }
        },
    )
    return planet, tables, repo, record


def written(repo: Path) -> list[str]:
    return sorted(str(p.relative_to(repo)) for p in repo.rglob("*") if p.is_file() and p.name != "miri_source.csv")


def test_build_writes_the_case_and_keeps_mie_only_with_a_miri_bin(survey: Survey) -> None:
    planet, tables, repo, _ = survey
    assert b.build(planet, *tables) == []
    spec = (repo / "runs/survey/planet_all.yaml").read_text()
    assert "cloud_model: powerlaw_mie" in spec
    assert "combo: [G395M, MIRI]" in spec
    assert "infer_lnM: true" in spec  # the mass is sampled, with its fractional error as the prior's sigma
    assert "prior_lnM_sigma: 0.0500 " in spec
    assert "tp_deep_param: Tint\n" in spec  # the survey never samples the temperature at 1 bar
    assert "T1bar" not in spec
    assert np.loadtxt(repo / "data/survey/planet/MIRI_LRS.csv", delimiter=",", skiprows=1).shape[0] == 2

    write_product(repo / "data/miri_source.csv", [10.2, 10.6, 11.0])  # no bin wholly inside 5-10 um
    assert b.build(planet, *tables) == []
    spec = (repo / "runs/survey/planet_all.yaml").read_text()
    assert "cloud_model: powerlaw\n" in spec
    assert "mie_species" not in spec
    assert "combo: [G395M]" in spec


def test_only_the_bin_that_holds_the_helium_line_is_left_out(survey: Survey) -> None:
    planet, tables, repo, _ = survey
    edges = [1.06, 1.07, 1.08, 1.09, 1.10]
    write_product(repo / "data/miri_source.csv", edges)
    planet["products"][1] = ("NIRISS", "v2", "SOSS.csv", ("csv", "data/miri_source.csv"))
    assert b.build(planet, *tables) == []
    fitted = np.loadtxt(repo / "data/survey/planet/SOSS.csv", delimiter=",", skiprows=1)
    assert fitted[:, 2].tolist() == [1.06, 1.07, 1.09]  # 1.08-1.09 um holds the line
    assert "# NIRISS bin 1.0800-1.0900 um left out" in (repo / "runs/survey/planet_all.yaml").read_text()


REFUSALS: dict[str, Callable[[dict[str, Any]], dict[str, Any]]] = {
    "failed comparison": lambda rec: rec | {"pass_all": False},
    "older Stage 1-3 recipe": lambda rec: rec | {"stage3_revision": 6},
    "no revision recorded": lambda rec: {k: v for k, v in rec.items() if k != "stage3_revision"},
    "not a science file": lambda rec: rec | {"science_files": []},
    "detector not compared": lambda rec: (
        rec | {"not_compared": {"nrs1": {"reason": "t", "science_file": "G395M_NRS1_R100.csv"}}}
    ),
    "judged before the slope check": lambda rec: (
        rec
        | {"groups": {"nrs1": {"checks": dict.fromkeys(b.PASS_BAR_CHECKS - {"slope_within_3_scaled_errors"}, True)}}}
    ),
    "no group judged": lambda rec: rec | {"groups": {}},
    "its detector not judged": lambda rec: rec | {"groups": {"nrs2": rec["groups"]["nrs1"]}},
    "pass_all set over a failed check": lambda rec: (
        rec
        | {
            "groups": {
                "nrs1": {"checks": dict.fromkeys(b.PASS_BAR_CHECKS, True) | {"slope_within_3_scaled_errors": False}}
            }
        }
    ),
}


@pytest.mark.parametrize("why", REFUSALS)
def test_a_reduction_that_is_not_accepted_is_refused_and_nothing_is_written(survey: Survey, why: str) -> None:
    planet, tables, repo, record = survey
    record.write_text(json.dumps(REFUSALS[why](json.loads(record.read_text()))))
    assert len(b.build(planet, *tables)) == 1
    assert written(repo) == []


def test_a_spectrum_of_a_held_revision_builds_alone_but_stops_a_full_rerun(
    survey: Survey, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    planet, tables, repo, record = survey
    monkeypatch.setattr(b, "PLANETS", [planet, planet | {"case": "other", "products": planet["products"][1:]}])
    by_name = dict(
        zip(("pscomppars.csv", "mass_most_precise.csv", "ars/ars_most_precise.csv"), tables[:3], strict=True)
    )
    monkeypatch.setattr(b, "_table", lambda name, _key: by_name.get(name, tables[3]))
    record.write_text(json.dumps(json.loads(record.read_text()) | {"stage3_revision": 5}))
    for every in ([], ["planet", "other"]):
        with pytest.raises(SystemExit, match="Planet: made at Stage 1-3 revision 5, the driver is at 7"):
            b.main(every)
    assert written(repo) == []
    b.main(["planet"])
    assert (repo / "data/survey/planet/G395M_NRS1_R100.csv").exists()
    assert "held Stage 1-3 revision 5, not 7" in capsys.readouterr().out


SLOPE = "slope_within_3_scaled_errors"


def fail_nrs2_slope_and_accept(record: Path, accepted: tuple[str, str], explanation: str = "known") -> None:
    """Make `record` fail like HAT-P-30b (nrs1 passes, nrs2 fails the slope), commit it and accept `accepted`.

    The record is committed in a git repository of its own; the acceptance row names that commit.
    """
    rec = json.loads(record.read_text())
    rec["pass_all"] = False
    rec["groups"]["nrs2"] = {"checks": dict.fromkeys(b.PASS_BAR_CHECKS, True) | {SLOPE: False}}
    record.write_text(json.dumps(rec))
    reduced = record.parents[1]
    git = ["git", "-C", str(reduced), "-c", "user.name=test", "-c", "user.email=test@example.org"]
    git += ["-c", f"core.hooksPath={reduced / 'no_hooks'}", "-c", "commit.gpgsign=false"]
    for args in (["init", "-q"], ["add", "Planet/compare.json"], ["commit", "-q", "-m", "x"]):
        subprocess.run([*git, *args], check=True, capture_output=True)
    commit = subprocess.run([*git, "rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()
    with (reduced / b.ACCEPTED_FAILURES).open("a") as fh:
        fh.write(f"Planet,{accepted[0]},{accepted[1]},{explanation},a stated choice,{commit}\n")


def test_a_failed_check_with_a_matching_acceptance_row_is_built(survey: Survey) -> None:
    planet, tables, repo, record = survey
    fail_nrs2_slope_and_accept(record, ("nrs2", SLOPE))
    assert b.build(planet, *tables) == []
    assert (repo / "data/survey/planet/G395M_NRS1_R100.csv").exists()


@pytest.mark.parametrize("explanation", b.STATUS_OF_EXPLANATION)
def test_a_failed_comparison_has_the_status_of_its_explanation_until_rerun(survey: Survey, explanation: str) -> None:
    record = survey[3]
    assert b.comparison_status("Planet") == "passes"
    fail_nrs2_slope_and_accept(record, ("nrs2", SLOPE), explanation)
    assert b.comparison_status("Planet") == b.STATUS_OF_EXPLANATION[explanation]
    record.write_text(json.dumps(json.loads(record.read_text()) | {"rerun": True}))
    assert b.comparison_status("Planet") == "FAILS"


def test_a_failed_check_with_no_acceptance_row_has_the_status_fails(survey: Survey) -> None:
    fail_nrs2_slope_and_accept(survey[3], ("nrs1", SLOPE))
    assert b.comparison_status("Planet") == "FAILS"


def test_a_failed_check_with_no_matching_acceptance_row_is_refused(survey: Survey) -> None:
    planet, tables, repo, record = survey
    fail_nrs2_slope_and_accept(record, ("nrs1", SLOPE))  # the row names the detector that passed
    assert len(b.build(planet, *tables)) == 1
    assert written(repo) == []


def test_an_acceptance_made_on_an_earlier_comparison_is_refused(survey: Survey) -> None:
    planet, tables, repo, record = survey
    fail_nrs2_slope_and_accept(record, ("nrs2", SLOPE))
    record.write_text(json.dumps(json.loads(record.read_text()) | {"rerun": True}))  # a rerun, not yet accepted
    (refusal,) = b.build(planet, *tables)
    assert "accept it again" in refusal
    assert written(repo) == []


def test_an_acceptance_that_names_a_branch_and_not_a_commit_is_refused(survey: Survey) -> None:
    planet, tables, repo, record = survey
    fail_nrs2_slope_and_accept(record, ("nrs2", SLOPE))
    table = record.parents[1] / b.ACCEPTED_FAILURES
    table.write_text(re.sub(r"[0-9a-f]{40}", "HEAD", table.read_text()))
    (refusal,) = b.build(planet, *tables)
    assert "full commit hash" in refusal
    assert written(repo) == []


def test_a_planet_with_products_of_several_modes_reads_each_target_and_refuses_a_missing_one(survey: Survey) -> None:
    planet, tables, repo, record = survey
    nircam = record.parents[1] / "Planet_F322W2"
    nircam.mkdir()
    rec = json.loads(record.read_text())
    groups = {"nrcalong": {"checks": dict.fromkeys(b.PASS_BAR_CHECKS, True)}}
    (nircam / "compare.json").write_text(
        json.dumps(rec | {"science_files": ["F322W2_NRCALONG_R100.csv"], "groups": groups})
    )
    planet["products"] += planets._nircam("Planet", "F322W2", "v3")
    (refusal,) = b.build(planet, *tables)  # the F322W2 spectrum is not there yet
    assert "Planet_F322W2" in refusal
    assert written(repo) == []

    write_product(nircam / "spectrum/F322W2_NRCALONG_R100.csv", [2.5, 2.6, 2.7])
    (refusal,) = b.build(planet, *tables)
    assert "extra_errors.py" in refusal  # NIRCam enters a fit only with its column error added
    total = nircam / "spectrum/F322W2_NRCALONG_R100_total_err.csv"
    write_product(total, [2.5, 2.6, 2.7], err=5e-5)
    (refusal,) = b.build(planet, *tables)
    assert "larger errors" in refusal
    write_product(total, [2.5, 2.6, 2.7], err=2e-4)
    (refusal,) = b.build(planet, *tables)
    assert "shared_noise.py" in refusal
    assert written(repo) == []
    write_correlation(nircam / "spectrum/F322W2_NRCALONG_R100.csv", 0.4)
    assert b.build(planet, *tables) == []
    spec = (repo / "runs/survey/planet_all.yaml").read_text()
    assert "combo: [G395M, MIRI, F322W2]" in spec
    assert "# Groups reduced in house: G395M, F322W2; used as published: MIRI." in spec
    fitted = np.loadtxt(repo / "data/survey/planet/F322W2_NRCALONG_R100_total_err.csv", delimiter=",", skiprows=1)
    assert np.allclose(fitted[:, 5], 2e-4 / (2 * 0.1))
    # by wavelength: two F322W2 bins, three G395M bins, two bins of the published MIRI spectrum
    assert "obs_correlation: bin_correlation.npz" in spec
    with np.load(repo / "data/survey/planet/bin_correlation.npz") as f:
        rho = f["correlation"]
        assert f["group"].tolist() == ["F322W2"] * 2 + ["G395M"] * 3 + ["MIRI"] * 2
        assert np.allclose(f["wl_lo"], [2.5, 2.6, 3.0, 3.1, 3.2, 9.0, 9.4])
        assert np.allclose(f["sigma"], [2e-4] * 2 + [1e-4] * 5)
    expected = np.zeros((7, 7))
    expected[:2, :2] = 0.4 * (1e-4 / 2e-4) ** 2  # the added error is each bin's own
    expected[2:5, 2:5] = 0.2
    np.fill_diagonal(expected, 1.0)
    assert np.allclose(rho, expected)


def test_the_matrix_of_the_kept_bins_is_fitted_and_that_of_another_reduction_is_refused(survey: Survey) -> None:
    planet, tables, repo, record = survey
    spectrum = record.parent / "spectrum/G395M_NRS1_R100.csv"
    write_product(spectrum, [0.9, 1.0, 1.07, 1.13, 1.2])  # the fit leaves out bins 0 (its window) and 2 (helium)
    (refusal,) = b.build(planet, *tables)
    assert "belongs to another version" in refusal
    assert written(repo) == []
    write_correlation(spectrum, np.add.outer(np.arange(4), np.arange(4)) / 10)
    assert b.build(planet, *tables) == []
    with np.load(repo / "data/survey/planet/bin_correlation.npz") as f:
        assert f["group"].tolist() == ["G395M"] * 2 + ["MIRI"] * 2
        assert np.allclose(f["correlation"][:2, :2], [[1.0, 0.4], [0.4, 1.0]])


def test_the_shared_errors_of_a_miri_visit_correlate_its_bins(tmp_path: Path) -> None:
    """The builder gives the covariance of the light curves' and the shared errors and refuses files of two versions."""
    source, edges = ("inhouse", "Planet_MIRI_LRS/MIRI_LRS_MIRIMAGE"), np.array([5.0, 5.25, 5.5, 5.75])
    folder = tmp_path / "Planet_MIRI_LRS/spectrum"
    folder.mkdir(parents=True)
    stem, header = "MIRI_LRS_MIRIMAGE_R100", ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih"
    centre, rp = 0.5 * (edges[:-1] + edges[1:]), np.full(3, 0.1)
    bins = np.stack([np.arange(3), centre, edges[:-1], edges[1:], rp], axis=1)
    low, high, own = 2.9e-4, 3.1e-4, 1.5e-4  # errors of Rp/R*
    together = np.array([[4e-4, 2e-4, -1e-4], [2.5e-4, 1.5e-4, 0.5e-4]])

    def write(ending: str, shared: b.FloatArray, extra: b.FloatArray) -> b.FloatArray:
        added = own**2 + np.sum(shared**2, axis=0)
        table = np.column_stack([bins, np.sqrt(low**2 + added), np.sqrt(high**2 + added), extra.T])
        more = "".join(f",e{k}" for k in range(len(extra)))
        np.savetxt(folder / f"{stem}{ending}.csv", table, "%r", ",", header=header + more, comments="")
        return table[:, 5:7].mean(axis=1)

    none = np.empty((0, 3))
    spectrum = folder / f"{stem}.csv"
    np.savetxt(spectrum, np.column_stack([bins, [low] * 3, [high] * 3]), "%r", ",", header=header, comments="")
    write_correlation(spectrum, 0.1)
    total = write("_total_err", together, none)
    with pytest.raises(error_correlation.NoMatrixError, match=r"extra_errors\.py"):
        error_correlation.product_correlation(source, tmp_path, 3)
    write("_shared_err", together, together)
    covariance = np.full((3, 3), 0.1 * 3e-4**2) + together.T @ together
    np.fill_diagonal(covariance, total**2)
    got = error_correlation.product_correlation(source, tmp_path, 3)
    assert np.allclose(got, covariance / np.outer(total, total), rtol=0, atol=1e-9)
    assert np.linalg.eigvalsh(got).min() > 0
    write("_total_err", np.zeros((2, 3)), none)  # total errors from before the shared ones
    with pytest.raises(error_correlation.NoMatrixError, match="another version"):
        error_correlation.product_correlation(source, tmp_path, 3)


def test_the_checks_required_of_a_comparison_are_the_checks_the_driver_makes() -> None:
    assert DRIVER_CHECKS == b.PASS_BAR_CHECKS


def test_a_product_cut_to_one_bin_is_refused_and_nothing_is_written(survey: Survey) -> None:
    planet, tables, repo, _ = survey
    write_product(repo / "data/miri_source.csv", [9.0, 9.8, 10.6])  # one bin inside the window
    with pytest.raises(ValueError, match=r"MIRI_LRS\.csv"):
        b.build(planet, *tables)
    assert written(repo) == []


@pytest.mark.parametrize("columns", [(4,), (5, 6)])  # Rp/Rs, then both its errors
def test_a_source_with_a_zero_depth_or_error_is_refused(survey: Survey, columns: tuple[int, ...]) -> None:
    _, _, repo, _ = survey
    path = repo / "data/miri_source.csv"
    rows = path.read_text().splitlines()
    cells = rows[2].split(",")
    for column in columns:
        cells[column] = "0"
    path.write_text("\n".join([*rows[:2], ",".join(cells), *rows[3:]]) + "\n")
    with pytest.raises(ValueError, match="non-positive depth or error"):
        b.load(("csv", "data/miri_source.csv"))


@pytest.mark.parametrize(
    ("want", "message"),
    [(["nonesuch"], r"unknown case\(s\) \['nonesuch'\]"), (["planet"], None)],
    ids=["unknown", "refused"],
)
def test_an_unknown_or_refused_case_exits_non_zero_and_writes_nothing(
    survey: Survey, monkeypatch: pytest.MonkeyPatch, want: list[str], message: str | None
) -> None:
    planet, (comp, mass, ars, uvt), repo, record = survey
    record.write_text(json.dumps(json.loads(record.read_text()) | {"pass_all": False}))  # the case is refused
    by_name = {"pscomppars.csv": comp, "mass_most_precise.csv": mass, "uv_assignment.csv": uvt}
    monkeypatch.setattr(b, "_table", lambda name, _key: by_name.get(name, ars))
    monkeypatch.setattr(b, "PLANETS", [planet])
    with pytest.raises(SystemExit) as stop:
        b.main(want)
    if message is None:
        assert stop.value.code == 1
    else:
        assert re.search(message, str(stop.value.code))
    assert written(repo) == []


@pytest.mark.parametrize(
    ("wavelength_aa", "flux"),
    [([1000.0, 2000.0, 3000.0], [1.0, -1.0, 1.0]), ([1000.0, 3000.0, 2000.0], [1.0, 1.0, 1.0])],
)
def test_a_uv_sed_with_negative_flux_or_unsorted_wavelength_is_refused(
    tmp_path: Path, wavelength_aa: list[float], flux: list[float]
) -> None:
    columns = [
        fits.Column(name="WAVELENGTH", format="D", array=wavelength_aa),
        fits.Column(name="FLUX", format="D", array=flux),
    ]
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(tmp_path / "sed.fits")
    with pytest.raises(ValueError, match="negative flux or unsorted wavelength"):
        uv.muscles_text(str(tmp_path / "sed.fits"), 5000.0)


def test_the_chemistry_template_has_every_key_vulcan3_requires() -> None:
    """vulcan3 refuses a configuration that omits any key of its default.yaml."""
    yaml = pytest.importorskip("yaml")
    vulcan3 = pytest.importorskip("vulcan3")
    default = yaml.safe_load((Path(vulcan3.__file__).parent / "configs/default.yaml").read_text())
    template = yaml.safe_load((Path(b.__file__).parent / "vulcan_template.yaml").read_text())
    assert sorted(set(default) - set(template)) == []


def test_the_orbit_distance_of_hatp11b_obeys_keplers_third_law() -> None:
    planet = next(p for p in planets.PLANETS if p["case"] == "hatp11b")
    comp = b._table("pscomppars.csv", "pl_name")
    mass = b._table("mass_most_precise.csv", "pl_name")
    ars = b._table("ars/ars_most_precise.csv", "pl_name")
    s = b._system(planet, comp, mass, ars)
    row = comp[planet["pl_name"]]
    kepler_au = (float(row["st_mass"]) * (float(row["pl_orbper"]) / 365.25) ** 2) ** (1 / 3)
    assert s["ars"] * s["rstar"] * b.RSUN / b.AU == pytest.approx(kepler_au, rel=0.01)
