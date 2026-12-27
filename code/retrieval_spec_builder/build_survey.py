"""Build every survey case: product spectra, vulcan3 config, atmosphere and UV files, and the run spec.

Run from this folder: python build_survey.py [case ...]. The planet table is planets.py; every rule applied here is in
extensive_methods.md "Building the fit input". A case is refused by name, and nothing is written for it, when one of
its in-house spectra is missing, failed its comparison without a matching row of ACCEPTED_FAILURES, was reduced under an
older Stage 1-3 recipe or lacks its error correlation, or when a file it would write is a reference of the reduction
pipeline's pass bar.
"""

import csv
import importlib.util
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path
from typing import Any

import error_correlation
import nominal
import numpy as np
import uv
from numpy.typing import NDArray
from planets import LONG_RUNS, PLANETS, RAW, STAR_RADII, fit_suffix

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
REPO = PAPER.parent / "vulcan-retrieval"  # specs, spectra and configs are written into the retrieval repo
TABLES = PAPER / "records/planet_parameters"
REDUCED = PAPER / "data/inhouse_reductions"
DRIVER = PAPER / "code/reduction_pipeline"
RSUN = 6.957e10  # cm, the IAU nominal solar radius
MJUP = 1.89813e30  # g
AU = 1.495978707e13  # cm, exact
HEADER = ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n"

WL_LO, WL_HI = 1.02, 5.25  # um: the fit window of every group but MIRI
# um: a MIRI LRS bin enters a fit only if it lies wholly inside (methods.md "Data")
WL_LO_MIRI, WL_HI_MIRI = 5.0, 10.0
# um, vacuum: the metastable He I triplet of an escaping atmosphere, which the model lacks. The bin that holds it is
# left out of every fit (extensive_methods.md "Building the fit input").
HELIUM_UM = 1.0833
# um: slack on a bin edge. Published edges are rebuilt from printed centres and widths, so an edge that sits on a
# limit, or two bins that only touch, can differ by the print rounding.
EDGE_TOL = 1e-6
MIN_BINS = 2  # the retrieval reads a product of two or more bins
OUTLIER_SIGMA = 5.0  # a bin this many of its own errors from the median of its six neighbours is listed
OUTLIER_HALF_WINDOW = 3  # neighbours on each side
WIDTH_RATIO_TOL = 0.05  # how far the median width / spacing may sit from 1 (full width) or 0.5 (half width)
NU_MIN = 1900.0  # cm^-1: lowest wavenumber of the model grid; 1e4 / NU_MIN = 5.26 um lies just past WL_HI
NU_MIN_MIRI = 826.0  # cm^-1: the same with MIRI bins; 1e4 / NU_MIN_MIRI = 12.1 um lies past WL_HI_MIRI
TIRR_RANGE = (0.4, 1.4)  # the prior on Tirr, in units of sqrt(2) Teq
# The checks of the pass bar (the driver's compare.py). A comparison written before one of them existed lacks it and
# is refused, so that the visit is compared again.
PASS_BAR_CHECKS = frozenset(
    {
        "median_abs_resid_below_0.5",
        "fraction_beyond_2sigma_below_0.05",
        "error_ratio_in_0.7_1.4",
        "slope_within_3_scaled_errors",
    }
)
# In REDUCED: the failed checks the maintainer accepted, one row each (target, detector, check, explanation, reason,
# commit of the compare.json accepted). A failed comparison is refused unless every failed check has a row. The
# explanation is "known" when a test shows that the check passes with the stated cause taken out, and "open" otherwise.
ACCEPTED_FAILURES = "accepted_comparisons.csv"
STATUS_OF_EXPLANATION = {"known": "differs, known explanation", "open": "differs, accepted, cause open"}

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]
Columns = tuple[FloatArray, FloatArray, FloatArray, FloatArray]  # centre, width, depth, error
Bins = tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]  # centre, lower edge, upper edge, depth, error
Product = list[Any]  # [group, visit, Bins, file name]: a list so that a cut can replace the bins in place
Planet = dict[str, Any]  # an entry of planets.PLANETS
System = dict[str, Any]  # the numbers of `_system`: floats and reference strings
Table = dict[str, dict[str, str]]  # a table of records/planet_parameters, by key


# ---- readers: each returns centre, full width (NaN if not given), depth (Rp/Rs)^2 and its error -------------------
def _read_tbl(path: Path) -> Columns:
    """Read an Exoplanet Archive transmission table: wavelength in um, then depth and its two errors in percent."""
    with path.open() as fh:
        rows = [ln.split() for ln in fh if ln.strip() and ln[0] not in "\\|"]
    wl = np.array([float(r[0]) for r in rows])
    bw = np.array([np.nan if r[1] == "null" else float(r[1]) for r in rows])
    dep = np.array([float(r[2]) for r in rows]) / 100.0
    err = 0.5 * (np.array([float(r[3]) for r in rows]) - np.array([float(r[4]) for r in rows])) / 100.0
    return wl, bw, dep, err


def _read_bell(path: Path) -> Columns:
    """Read a table of wavelength, full bin width, depth and error, with one header line."""
    d = np.loadtxt(path, skiprows=1)
    return d[:, 0], d[:, 1], d[:, 2], d[:, 3]


def _read_chubb(path: Path) -> Columns:
    """Read a table with the depth and its error in columns 5 and 6 and no bin width, with one header line."""
    d = np.loadtxt(path, skiprows=1)
    return d[:, 0], np.full(len(d), np.nan), d[:, 5], d[:, 6]


def _read_radica(path: Path) -> Columns:
    """Read a comma-separated table of wavelength, half bin width, and depth and error in ppm."""
    with path.open() as fh:
        rows = [ln.split(",") for ln in fh if ln.strip() and ln[0] != "#" and not ln.startswith("wave")]
    d = np.array([[float(x) for x in r[:4]] for r in rows])
    return d[:, 0], 2 * d[:, 1], d[:, 2] * 1e-6, d[:, 3] * 1e-6


READERS = {"tbl": _read_tbl, "bell": _read_bell, "chubb": _read_chubb, "radica": _read_radica}


def _edges(wl: FloatArray, bw: FloatArray) -> tuple[FloatArray, FloatArray]:
    """Return the lower and upper bin edges (um) from centres and a full or half width, else from the neighbours."""
    if np.all(np.isfinite(bw)):
        ratio = float(np.median(bw[1:] / np.diff(wl)))
        if abs(ratio - 0.5) < WIDTH_RATIO_TOL:  # the column holds the half width (bins touch)
            bw = 2 * bw
        elif abs(ratio - 1.0) > WIDTH_RATIO_TOL:
            raise ValueError(
                f"width/spacing {ratio:.3f}, neither full nor half width: check the width column of the source table"
            )
        return wl - bw / 2, wl + bw / 2
    mid = 0.5 * (wl[1:] + wl[:-1])
    return np.concatenate([[2 * wl[0] - mid[0]], mid]), np.concatenate([mid, [2 * wl[-1] - mid[-1]]])


class NotAcceptedError(Exception):
    """An in-house spectrum that may not enter a fit; the message says why."""


def _driver_revisions(target: str) -> tuple[int, list[int]]:
    """Return the Stage 1-3 revision of a target's mode and the older ones still held in use, read from the driver."""
    spec = importlib.util.spec_from_file_location("reduction_driver", DRIVER / "reduce.py")
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load the reduction driver {DRIVER / 'reduce.py'}: check that the file exists")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.revision_of(target), module.held_revisions_of(target)


def _reference_files() -> set[Path]:
    """Return every published spectrum the pass bar compares with (`pub_file` in the driver's targets.toml)."""
    found: set[Path] = set()

    def walk(node: dict[str, Any]) -> None:
        for key, value in node.items():
            if isinstance(value, dict):
                walk(value)
            elif key == "pub_file":
                found.add((PAPER / value).resolve())

    walk(tomllib.loads((DRIVER / "targets.toml").read_text()))
    return found


def _failed_checks(groups: dict[str, Any]) -> set[tuple[str, str]]:
    """Return the failed (detector, check) pairs of a compare.json's groups."""
    return {(det, check) for det, group in groups.items() for check, ok in group["checks"].items() if ok is not True}


def _check_accepted(target: str, record: Path, failed: set[tuple[str, str]]) -> str:
    """Return the status of a failed comparison; raise NotAcceptedError unless each failed check has an accepting row.

    The row's commit must hold this very file, so that a rerun needs a fresh acceptance.
    """
    table = REDUCED / ACCEPTED_FAILURES
    if not table.exists():
        raise NotAcceptedError(f"{target}: {record} failed the pass bar and {table} is missing: restore it from git")
    with table.open() as fh:
        rows = [r for r in csv.DictReader(fh) if r["target"] == target and (r["detector"], r["check"]) in failed]
    missing = sorted(failed - {(r["detector"], r["check"]) for r in rows})
    if not failed or missing:
        raise NotAcceptedError(
            f"{target}: {record} failed the pass bar ({missing or 'no failed check named'}) with no accepting row "
            f"in {table}: diagnose the failure; only the maintainer adds a row"
        )
    for commit in sorted({r["commit"] for r in rows}):
        if not re.fullmatch(r"[0-9a-f]{40}", commit):  # a branch or HEAD would follow a rerun
            raise NotAcceptedError(f"{target}: {table} names {commit!r}, not a full commit hash: write the 40-hex hash")
        shown = subprocess.run(
            ["git", "-C", str(record.parent), "show", f"{commit}:./{record.name}"], capture_output=True, check=False
        )
        if shown.returncode != 0 or shown.stdout != record.read_bytes():
            raise NotAcceptedError(
                f"{target}: {table} accepts {record} as of commit {commit}, and the file differs from that commit: "
                "the comparison was rerun, so the maintainer must accept it again with the new commit"
            )
    explanations = {r["explanation"] for r in rows}
    if not explanations <= STATUS_OF_EXPLANATION.keys():
        raise NotAcceptedError(f"{target}: {table} has explanation {sorted(explanations)}: write known or open")
    return STATUS_OF_EXPLANATION["open" if "open" in explanations else "known"]


def comparison_status(target: str) -> str:
    """Return a visit's status against its published spectrum: "passes", a STATUS_OF_EXPLANATION value or "FAILS"."""
    record = REDUCED / target / "compare.json"
    failed = _failed_checks(json.loads(record.read_text())["groups"])
    if not failed:
        return "passes"
    try:
        return _check_accepted(target, record, failed)
    except NotAcceptedError:
        return "FAILS"


def _muscles_file(u: dict[str, str]) -> Path:
    """Return the host's MUSCLES file (`file_path` of uv_assignment.csv, under the paper folder); refuse if absent."""
    path = PAPER / u["file_path"]
    if not path.exists():
        raise FileNotFoundError(f"{u['host']}: the MUSCLES file {path} is missing: download {u['url']} there")
    return path


def _inhouse_path(target: str, stem: str) -> Path:
    """Return the accepted in-house spectrum of one product; raise NotAcceptedError otherwise."""
    name = f"{stem}_R100.csv"
    path = REDUCED / target / "spectrum" / name
    record = REDUCED / target / "compare.json"
    if not path.exists() or not record.exists():
        raise NotAcceptedError(f"{target} {name}: {path} or {record} is missing: reduce {target} with the driver")
    rec = json.loads(record.read_text())
    if name not in rec.get("science_files", []):
        raise NotAcceptedError(f"{target} {name}: not in the science files of {record}")
    if name in {d["science_file"] for d in rec.get("not_compared", {}).values()}:
        raise NotAcceptedError(f"{target} {name}: its detector is not compared with a published spectrum ({record})")
    groups = rec.get("groups") or {}
    detector = stem.rsplit("_", 1)[-1].lower()  # the stem ends in the detector (compare.py)
    if detector not in groups:
        raise NotAcceptedError(f"{target} {name}: its detector {detector} has no pass-bar group in {record}")
    unjudged = sorted({check for group in groups.values() for check in PASS_BAR_CHECKS - set(group.get("checks", {}))})
    if not groups or unjudged:
        raise NotAcceptedError(
            f"{target} {name}: {record.name} was not judged on {unjudged or sorted(PASS_BAR_CHECKS)} of the pass "
            "bar: run the driver's compare.py for the target again"
        )
    failed = _failed_checks(groups)
    if (rec.get("pass_all") is True) == bool(failed):
        raise NotAcceptedError(
            f"{target} {name}: {record.name} says pass_all {rec.get('pass_all')} but its checks fail on "
            f"{sorted(failed)}: the record is inconsistent, run the driver's compare.py for the target again"
        )
    if failed:
        _check_accepted(target, record, failed)
    revision, held = _driver_revisions(target)
    if rec.get("stage3_revision") not in (revision, *held):
        raise NotAcceptedError(
            f"{target} {name}: reduced under Stage 1-3 revision {rec.get('stage3_revision')}, the driver "
            f"is at {revision}: reduce it again"
        )
    if rec["stage3_revision"] != revision:
        print(f"note: {target} {name} is at the held Stage 1-3 revision {rec['stage3_revision']}, not {revision}")
    return _with_extra_error(path, stem) if fit_suffix(stem) else path


def _with_extra_error(accepted: Path, stem: str) -> Path:
    """Return the file with the errors the driver's extra_errors.py adds, checked against the accepted spectrum."""
    path = accepted.with_name(f"{accepted.stem}{fit_suffix(stem)}.csv")
    if not path.exists():
        raise NotAcceptedError(f"{path} is missing: run the driver's extra_errors.py for the target")
    ours, total = (np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2) for p in (accepted, path))
    same_bins = ours.shape == total.shape and np.array_equal(ours[:, :5], total[:, :5])
    if not same_bins or np.any(total[:, 5:] <= ours[:, 5:]):
        raise NotAcceptedError(f"{path} is not {accepted.name} with larger errors: run extra_errors.py again")
    return path


def load(src: tuple[Any, ...]) -> Bins:
    """Read one source of a product, sorted by wavelength.

    Parameters
    ----------
    src : tuple
        A source entry of `planets.PLANETS`: ("csv", repo path), ("inhouse", "<target>/<stem>") or
        (reader name, path under RAW, lowest wavelength, highest wavelength, bins kept).

    Returns
    -------
    wl, lo, hi, depth, depth_err : ndarray [nbin]
        Bin centre, lower and upper edge (um), transit depth (Rp/Rs)^2 and its error.

    Raises
    ------
    ValueError
        A depth or an error is not positive. An in-house spectrum that is not accepted raises `NotAcceptedError`
        (see `_inhouse_path`).
    """
    kind = src[0]
    if kind in ("csv", "inhouse"):  # the product format: Rp/Rs with a lower and an upper error
        path = REPO / src[1] if kind == "csv" else _inhouse_path(*src[1].split("/"))
        d = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1))
        d = d[np.argsort(d[:, 1])]
        r, e = d[:, 4], 0.5 * (np.abs(d[:, 5]) + np.abs(d[:, 6]))  # as the retrieval reads them (observations.py)
        out = d[:, 1], d[:, 2], d[:, 3], r**2, 2 * r * e
    else:
        wl, bw, dep, err = READERS[kind](RAW / src[1])
        sel = (wl >= src[2]) & (wl <= src[3])
        o = np.argsort(wl[sel])
        wl, bw, dep, err = (x[sel][o][: src[4]] for x in (wl, bw, dep, err))
        out = wl, *_edges(wl, bw), dep, err
    if not np.all((out[3] > 0) & (out[4] > 0)):
        raise ValueError(f"{src}: non-positive depth or error; check the source file")
    return out


def _list_outliers(group: str, d: Bins) -> list[str]:
    """Name the single bins far from their neighbours. They stay in the fit: an outlier bin is never dropped."""
    wl, _, _, dep, err = d
    notes = []
    for i in range(wl.size):
        nb = [j for j in range(max(0, i - OUTLIER_HALF_WINDOW), min(wl.size, i + OUTLIER_HALF_WINDOW + 1)) if j != i]
        if abs(dep[i] - np.median(dep[nb])) > OUTLIER_SIGMA * err[i]:
            notes.append(
                f"{group} bin at {wl[i]:.4f} um is more than {OUTLIER_SIGMA:.0f} sigma from its neighbours (kept)"
            )
    return notes


def _mode_of(group: str) -> str:
    """Return the instrument mode of a group name: the group without its visit suffix `_v<n>`."""
    return re.sub(r"_v\d+$", "", group)


def _shared(products: list[Product], others: list[Product]) -> list[BoolArray]:
    """For each product, mark the bins that share more than EDGE_TOL of wavelength with a bin of `others`."""
    o_lo = np.concatenate([d[2][1] for d in others])
    o_hi = np.concatenate([d[2][2] for d in others])
    return [
        (np.minimum(d[2][2][:, None], o_hi) - np.maximum(d[2][1][:, None], o_lo) > EDGE_TOL).any(axis=1)
        for d in products
    ]


def _noise_per_width(products: list[Product], masks: list[BoolArray]) -> float:
    """Median of sigma sqrt(bin width) over the marked bins of all `products`."""
    return float(
        np.median(
            np.concatenate(
                [d[2][4][m] * np.sqrt(d[2][2][m] - d[2][1][m]) for d, m in zip(products, masks, strict=True)]
            )
        )
    )


def overlap_rule(data: list[Product]) -> list[str]:
    """Where bins of two modes overlap, keep the mode with the smaller error per unit wavelength; cut the other's.

    A pair of modes has one winner. Its error is the median of sigma sqrt(bin width) over the bins that share
    wavelength with the other mode, pooled over the mode's visits, so modes at different resolutions compare
    fairly. Every bin of the loser that shares wavelength with a bin of the winner is cut; a bin in a gap of the
    winner's coverage stays.

    Parameters
    ----------
    data : list of [group, visit, columns, file name]
        The products of one case. The columns (wl, lo, hi, depth, error) of the losing products are cut in place.

    Returns
    -------
    list of str
        One line per pair of modes that was cut, for the spec header.
    """
    cuts = []
    modes = sorted({_mode_of(d[0]) for d in data})
    for i, a in enumerate(modes):
        for b in modes[i + 1 :]:
            prods_a = [d for d in data if _mode_of(d[0]) == a and d[2][0].size]
            prods_b = [d for d in data if _mode_of(d[0]) == b and d[2][0].size]
            if not prods_a or not prods_b:
                continue
            in_a, in_b = _shared(prods_a, prods_b), _shared(prods_b, prods_a)
            if not any(m.any() for m in in_a):
                continue
            if _noise_per_width(prods_a, in_a) <= _noise_per_width(prods_b, in_b):
                win, lose, masks = a, prods_b, in_b
            else:
                win, lose, masks = b, prods_a, in_a
            gone = np.concatenate([d[2][0][m] for d, m in zip(lose, masks, strict=True)])
            for d, m in zip(lose, masks, strict=True):
                d[2] = tuple(x[np.logical_not(m)] for x in d[2])
            cuts.append(
                f"{_mode_of(lose[0][0])} cut over {gone.min():.2f}-{gone.max():.2f} um ({gone.size} bins), "
                f"where {win} has the smaller error per unit wavelength"
            )
    return cuts


def _csv_text(wl: FloatArray, lo: FloatArray, hi: FloatArray, dep: FloatArray, err: FloatArray) -> str:
    """Return the text of a product file (bins in um, Rp/Rs and its error) from the depth and its error."""
    r = np.sqrt(dep)
    e = err / (2 * r)
    rows = [
        f"{i},{row[0]:.10g},{row[1]:.10g},{row[2]:.10g},{row[3]:.10g},{row[4]:.10g},{row[4]:.10g}\n"
        for i, row in enumerate(zip(wl, lo, hi, r, e, strict=True))
    ]
    return HEADER + "".join(rows)


def _table(name: str, key: str) -> Table:
    """Read a table of records/planet_parameters as rows keyed by the column `key`."""
    with (TABLES / name).open() as fh:
        return {r[key]: r for r in csv.DictReader(fh)}


def _config_text(
    p: Planet,
    case_dir: str,
    rp_1bar: float,
    r_mbar: float,
    s: System,
    mp_g: float,
    a_au: float,
    sflux_rel: str,
    uv_note: str,
    teq: float,
) -> str:
    """Return the vulcan3 configuration: the template with this planet's numbers and a header on their sources."""
    t = (HERE / "vulcan_template.yaml").read_text()
    head = (
        f"# VULCAN3 configuration ({p['label']}), the sulfur survey's chemistry baseline: the WASP-107b case's\n"
        "# chemistry settings with this planet's numbers, at the 10000-step cap, on the 100 bar to 1e-8 bar grid.\n"
        "# Paths resolve against the working directory: run from the vulcan-retrieval root.\n"
        f"# System: NASA Exoplanet Archive composite host (R* {s['rstar']:.4g} R_Sun{s['rstar_ref']}, "
        f"Teff {s['teff']:.0f} K); the most precise archive\n"
        f"# a/R* ({s['ars']:.4g}, {s['ars_ref']}) and mass ({s['mp_mj']:.4g} M_J, {s['mass_ref']}); "
        f"a = {a_au:.5f} AU, Teq = Teff / sqrt(2 a/R*) = {teq:.0f} K. gs = G Mp / Rp^2.\n"
    )
    t = head + "# ====== Setting up the elements" + t.split("# ====== Setting up the elements", 1)[1]
    stem = f"{p['case']}_survey"
    subs = [
        (r"^atm_file: .*$", f"atm_file: {case_dir}/atm_{stem}.txt"),
        (r"^# MUSCLES .*$", f"# {uv_note}"),
        (r"^sflux_file: .*$", f"sflux_file: {sflux_rel}"),
        (r"^vul_ini: output/\S+", f"vul_ini: output/{stem}-nominal.vul"),
        (r"^out_name: \S+", f"out_name: {stem}.vul"),
        (r"^r_star: \S+ ", f"r_star: {s['rstar']} "),
        (
            r"^# Rp: the radius at 1 bar.*\n# Rp/Rs .*$",
            (
                f"# Rp: the radius at 1 bar, hydrostatic below the 1 mbar transit radius ({r_mbar:.4e} cm,\n"
                f"# Rp/Rs {r_mbar / (s['rstar'] * RSUN):.5f}) on the nominal profile"
            ),
        ),
        (r"^Rp: .*$", f"Rp: {rp_1bar:.4e}"),
        (r"^Mp: .*$", f"Mp: {mp_g:.5e}"),
        (r"^orbit_radius: .*?  #", f"orbit_radius: {a_au:.5f}  #"),
    ]
    for pat, rep in subs:
        t, n = re.subn(pat, rep, t, count=1, flags=re.MULTILINE)
        if n != 1:
            raise ValueError(f"vulcan_template.yaml has no line matching {pat}: restore the line or update the pattern")
    return t


def _setkey(t: str, key: str, text: str) -> str:
    """Replace the value of a two-space-indented key of the spec template."""
    t, n = re.subn(rf"^  {key}: .*$", f"  {key}: {text}", t, count=1, flags=re.MULTILINE)
    if n != 1:
        raise ValueError(f"spec_template.yaml has no key {key}: restore the key or fix the name")
    return t


def _insert_after(t: str, key: str, lines: list[str]) -> str:
    """Insert two-space-indented lines after the line of a key of the spec template."""
    m = re.search(rf"^  {key}: .*\n", t, flags=re.MULTILINE)
    if m is None:
        raise ValueError(f"spec_template.yaml has no key {key}: restore the key or fix the name")
    return t[: m.end()] + "".join(f"  {ln}\n" for ln in lines) + t[m.end() :]


def _spec_text(p: Planet, f: dict[str, Any]) -> str:
    """Return the run spec: the template with this case's products, radii, priors and header (`f` from `build`)."""
    t = (HERE / "spec_template.yaml").read_text()
    queue = "gpu_long" if p["case"] in LONG_RUNS else "gpu_normal"
    head = (
        "\n".join(f"# {ln}" for ln in f["header"])
        + f"\n#\n#   python tools/submit.py runs/survey/{p['spec']}.yaml --queue {queue} [--dry-run]\n\n"
    )
    t = head + "runtime:" + t.split("runtime:", 1)[1]
    prod = "{" + ", ".join(f"{g}: [{', '.join(v)}]" for g, v in f["products"].items()) + "}"
    s = f["sys"]
    tirr_lo, tirr_hi = TIRR_RANGE
    t = _setkey(t, "run_label", p["label"])
    t = _setkey(t, "vulcan_cfg_name", f["cfg_rel"])
    t = _setkey(
        t,
        "rp_cm",
        f"{f['rp_cm']:.6e}                # Rp/Rs {f['rp_cm'] / f['rstar_cm']:.5f} (median depth of the fitted bins)",
    )
    t = _setkey(t, "rstar_cm", f"{f['rstar_cm']:.6e}")
    t = _setkey(
        t,
        "tp_gravity_cgs",
        f"{f['g']:.2f}                # G Mp / rp_cm^2, Mp {s['mp_mj']:.4g} M_J ({s['mass_ref']})",
    )
    t = _setkey(t, "obs_dir", f["case_dir"])
    t = _setkey(t, "obs_products", prod)
    t = _setkey(t, "combo", f"[{', '.join(f['products'])}]")
    t = _setkey(t, "obs_correlation", error_correlation.FILE_NAME)
    t = _setkey(t, "offset_reference", f"{f['ref']}                 # the bluest group")
    t = _setkey(t, "obs_wl_lo", f"{WL_LO:.2f}                        # um: the blue edge of every survey fit")
    t = _setkey(t, "obs_wl_hi", f"{f['wl_hi']:.2f}")
    t = _setkey(t, "nu_min", f"{f['nu_min']:.1f}                        # cm^-1 ({1e4 / f['nu_min']:.2f} um)")
    t = _setkey(
        t,
        "prior_Tirr",
        f"[{tirr_lo * np.sqrt(2) * f['teq']:.1f}, {tirr_hi * np.sqrt(2) * f['teq']:.1f}]            "
        f"# [{tirr_lo}, {tirr_hi}] x sqrt(2) Teq (Teq {f['teq']:.0f} K), as the earlier survey files; "
        "inside the ranges of Fu, Mukherjee and Lothringer",
    )
    t = _setkey(
        t,
        "prior_lnM_sigma",
        f"{s['mass_frac_err']:.4f}             # the mass's fractional error: sigma of the normal prior on M / M0",
    )
    t = _setkey(
        t,
        "prior_Tint",
        "[100.0, 700.0]           # K: the WASP-39b fit is flat in likelihood from 250 K down to 100 K, and its "
        "cold solves certify there; the top is the hottest interiors Thorngren et al. 2019 predict (maintainer)",
    )
    t = _setkey(
        t,
        "prior_log10kappa",
        "[-4.0, 1.0]          # IR opacity, cm^2/g: the top a decade above the ~1 cm^2/g the WASP-39b data prefer",
    )
    t = _setkey(
        t,
        "prior_log10gamma",
        "[-3.0, 0.3010299956639812]  # gamma 0.001-2, as the earlier survey files and the WASP-39b case; "
        "above 1 a mild upper inversion",
    )
    t = _setkey(t, "prior_lnKzz", f"[{np.log(1e-2)!r}, {np.log(1e3)!r}]  # constant Kzz 1e7-1e12 about 1e9 cm^2/s")
    t = _setkey(t, "prior_lnR0", f"[{np.log(0.8)!r}, {np.log(1.2)!r}]  # +-20% in radius")
    t = _setkey(
        t,
        "prior_offset_ppm",
        "[-600.0, 600.0]    # ppm, per group but the reference: measured JWST offsets reach 282-482 ppm",
    )
    t = _setkey(t, "c_o_prior_shape", "linear                 # uniform in C/O, as Ahrer et al. 2026")
    t = _setkey(
        t,
        "stellar_contamination",
        "false                # no unocculted-spot term (Dubey et al. 2026; Ahrer et al. 2026)",
    )
    if queue == "gpu_long":
        t = _setkey(t, "walltime_seconds", "244800             # 68 h governor: gpu_long (72 h) less the 4 h headroom")
    t = _setkey(t, "infer_cloud_fraction", "false          # one cloud over the whole limb")
    t = _setkey(t, "cloud_model", "powerlaw_mie" if f["mie"] else "powerlaw")
    if f["mie"]:
        t = _insert_after(
            t,
            "prior_cloud_alpha",
            [
                f"mie_species: {f['mie'][0]}                # {f['mie'][1]}",
                "mie_ln_sigma: 0.5                      # the log-normal width of Mullens et al. 2024",
                (
                    "prior_log10X_mie: [-11.0, 0.0]         "
                    "# log10 mass fraction of the condensate, the range of Dubey et al. 2026"
                ),
                "prior_log10r_mie: [-3.0, 1.0]          # log10 median radius, um: the table's whole range",
            ],
        )
    return t


def _system(p: Planet, comp: Table, mass: Table, ars: Table) -> System:
    """Return the host star (composite table, `STAR_RADII` first), and the mass and a/R* of the most precise rows."""
    c, m, a = comp[p["pl_name"]], mass[p["pl_name"]], ars[p["pl_name"]]
    rstar, rstar_ref = STAR_RADII.get(p["case"], (float(c["st_rad"]), ""))
    return {
        "rstar": rstar,
        "rstar_ref": f" from {rstar_ref}" if rstar_ref else "",
        "teff": float(c["st_teff"]),
        "ars": float(a["ratdor"]),
        "ars_ref": a["reference"],
        "logg": float(c["st_logg"]),
        "teff_err": 0.5 * (float(c["st_tefferr1"]) - float(c["st_tefferr2"])),
        "mp_mj": float(m["mass_mjup"]),
        "mass_frac_err": float(m["frac_err"]),
        "mass_ref": m["reference"],
    }


def _case_files(p: Planet, s: System, rp_cm: float, uvt: Table) -> tuple[dict[str, str], str, float, float]:
    """Return the atmosphere, UV and vulcan3 files ({repo path: text}), the config path, gravity (cgs) and Teq (K)."""
    case_dir = f"data/survey/{p['case']}"
    rstar_cm, mp_g = s["rstar"] * RSUN, s["mp_mj"] * MJUP
    a_au = s["ars"] * rstar_cm / AU
    teq = s["teff"] / np.sqrt(2 * s["ars"])
    g = nominal.G * mp_g / rp_cm**2
    u = uvt[p["host"]]
    sflux_rel = f"{case_dir}/sflux_{p['case']}_survey.txt"
    own = (
        "the host's own spectrum"
        if u["own_or_nearest"] == "own"
        else f"the MUSCLES star nearest the host's Teff ({u['muscles_teff_K']} K)"
    )
    uv_note = f"MUSCLES {u['muscles_star']}, {own}, scaled to sigma Teff^4 of the host with a blackbody tail"
    cfg_rel = f"{case_dir}/{p['case']}_survey.yaml"
    files = {
        f"{case_dir}/atm_{p['case']}_survey.txt": nominal.atm_text(g, teq),
        sflux_rel: uv.muscles_text(str(_muscles_file(u)), s["teff"]),
        cfg_rel: _config_text(
            p, case_dir, nominal.radius_1bar(rp_cm, mp_g, teq), rp_cm, s, mp_g, a_au, sflux_rel, uv_note, teq
        ),
    }
    return files, cfg_rel, g, teq


def build(p: Planet, comp: Table, mass: Table, ars: Table, uvt: Table) -> list[str]:
    """Build one case into the retrieval repo.

    Parameters
    ----------
    p : dict
        The planet's entry of `planets.PLANETS`.
    comp : dict
        The composite table, by planet name.
    mass : dict
        The most precise mass of each planet.
    ars : dict
        The most precise a/R* of each planet.
    uvt : dict
        The UV assignment, by host.

    Returns
    -------
    list of str
        The reasons the case is refused (nothing is written then), or an empty list.

    Raises
    ------
    ValueError
        No bin is left to fit, or a product keeps fewer than `MIN_BINS` bins after the cuts.
    """
    case_dir = f"data/survey/{p['case']}"
    references = _reference_files()
    data: list[Product] = []
    refused: list[str] = []
    left_out: list[str] = []
    correlations: dict[str, tuple[FloatArray, FloatArray]] = {}  # each file's lower bin edges and matrix
    for group, visit, name, src in p["products"]:
        if (REPO / case_dir / name).resolve() in references:
            refused.append(
                f"{p['label']} {name}: this file is the pass bar's published reference (targets.toml); move "
                f"the reference before building"
            )
            continue
        try:
            d = load(src)
            correlations[name] = d[1], error_correlation.product_correlation(src, REDUCED, d[1].size)
        except (NotAcceptedError, error_correlation.NoMatrixError) as reason:
            refused.append(str(reason))
            continue
        wl, lo, hi = d[:3]
        if _mode_of(group) == "MIRI":
            sel = (lo >= WL_LO_MIRI - EDGE_TOL) & (hi <= WL_HI_MIRI + EDGE_TOL)
        else:
            sel = (wl >= WL_LO) & (wl <= WL_HI)
        if not sel.any():
            left_out.append(f"{name} has no bin inside the fit window and is not used")
            continue
        helium = sel & (lo < HELIUM_UM) & (hi > HELIUM_UM)
        for i in np.flatnonzero(helium):
            left_out.append(
                f"{group} bin {lo[i]:.4f}-{hi[i]:.4f} um left out: it holds the He I {HELIUM_UM} um triplet, which the "
                "model lacks"
            )
        sel &= np.logical_not(helium)
        data.append([group, visit, tuple(x[sel] for x in d), name])
    if refused:
        return refused
    cuts = left_out + overlap_rule(data)
    data = [d for d in data if d[2][0].size]
    if not data:
        raise ValueError(f"{p['label']}: no bin is left to fit; check the source files and the fit window")
    for group, _, d, name in data:
        if d[0].size < MIN_BINS:
            raise ValueError(
                f"{p['label']} {name}: {d[0].size} bin is left after the cuts, and the retrieval reads a "
                f"product of {MIN_BINS} or more"
            )
        cuts += _list_outliers(group, d)
    s = _system(p, comp, mass, ars)
    files: dict[str, str] = {}
    blocks: list[error_correlation.Block] = []
    products: dict[str, list[str]] = {}
    for group, _, d, name in data:
        files[f"{case_dir}/{name}"] = _csv_text(*d)
        every_lo, matrix = correlations[name]
        kept = np.isin(every_lo, d[1])
        blocks.append((group, *d[:3], d[4], matrix[np.ix_(kept, kept)]))
        products.setdefault(group, []).append(name)
    ref = min(data, key=lambda d: d[2][0].min())[0]
    wl_all = np.concatenate([d[2][0] for d in data])
    dep_all = np.concatenate([d[2][3] for d in data])
    rstar_cm = s["rstar"] * RSUN
    rp_cm = float(np.sqrt(np.median(dep_all)) * rstar_cm)
    more, cfg_rel, g, teq = _case_files(p, s, rp_cm, uvt)
    files.update(more)
    miri = any(_mode_of(group) == "MIRI" for group in products)
    mie = p["mie"] if miri else None  # the Mie cloud is for the 10 um silicate band: no MIRI bin, no Mie cloud
    if p["mie"] and not miri:
        cuts.append("No MIRI bin is fitted, so the Mie cloud is off")
    inhouse = {group for group, _, _, src in p["products"] if src[0] == "inhouse"}
    origin = {
        "reduced in house": [g for g in products if g in inhouse],
        "used as published": [g for g in products if g not in inhouse],
    }
    header = [
        f"{p['label']}: groups {', '.join(products)}, {wl_all.min():.2f}-{wl_all.max():.2f} um, "
        "under the power-law cloud" + (f" plus {mie[0]} Mie." if mie else "."),
        "Groups " + "; ".join(f"{how}: {', '.join(gs)}" for how, gs in origin.items() if gs) + ".",
        *cuts,
        "Generated by the survey builder; the rules are in the survey's methods.md.",
    ]
    f = {
        "header": header,
        "products": products,
        "sys": s,
        "cfg_rel": cfg_rel,
        "rp_cm": rp_cm,
        "rstar_cm": rstar_cm,
        "g": g,
        "mie": mie,
        "case_dir": case_dir,
        "ref": ref,
        "wl_hi": WL_HI_MIRI if miri else WL_HI,
        "nu_min": NU_MIN_MIRI if miri else NU_MIN,
        "teq": teq,
    }
    files[f"runs/survey/{p['spec']}.yaml"] = _spec_text(p, f)
    matrix_file = error_correlation.file_bytes(blocks)
    # Every file is rendered before the first is written, so a failure above leaves the case as it was.
    for rel, text in files.items():
        (REPO / rel).parent.mkdir(parents=True, exist_ok=True)
        (REPO / rel).write_text(text)
    (REPO / case_dir / error_correlation.FILE_NAME).write_bytes(matrix_file)
    print(
        f"{p['spec']}: {wl_all.size} bins {wl_all.min():.3f}-{wl_all.max():.3f} um, Teq {teq:.0f} K, ref {ref}, "
        f"cuts {len(cuts)}"
    )
    return []


def refuse_held_spectra(planets: list[Planet]) -> None:
    """Stop a full rerun that would read a spectrum made under a held, older Stage 1-3 revision.

    Raises
    ------
    SystemExit
        An in-house spectrum is not at its mode's current revision; the message names each visit.
    """
    targets = sorted({src[1].split("/")[0] for p in planets for *_, src in p["products"] if src[0] == "inhouse"})
    old = []
    for target in targets:
        record, (revision, _) = REDUCED / target / "compare.json", _driver_revisions(target)
        made = json.loads(record.read_text()).get("stage3_revision") if record.exists() else None
        if made != revision:
            old.append(f"{target}: made at Stage 1-3 revision {made}, the driver is at {revision}")
    if old:
        raise SystemExit(
            "A full rerun needs every spectrum at the driver's current revision (NIRCam 2: the row-by-row noise "
            "is subtracted). Reduce these visits again first:\n  " + "\n  ".join(old) + "\n"
            "To build a single planet, name its case: it may use a revision in held_stage3_revisions (NIRCam 1)."
        )


def main(want: list[str]) -> None:
    """Build the cases named in `want`, or every case when it is empty, and print the reasons any was refused.

    Building every case sets up a full rerun of the survey, so `refuse_held_spectra` is checked first.

    Parameters
    ----------
    want : list of str
        Case names (the `case` of a `planets.PLANETS` entry).
    """
    comp = _table("pscomppars.csv", "pl_name")
    mass = _table("mass_most_precise.csv", "pl_name")
    uvt = _table("uv_assignment.csv", "host")
    ars = _table("ars/ars_most_precise.csv", "pl_name")
    unknown = sorted(set(want) - {p["case"] for p in PLANETS})
    if unknown:
        raise SystemExit(f"unknown case(s) {unknown}; the cases are the `case` names in planets.py")
    if not {p["case"] for p in PLANETS} - set(want or [p["case"] for p in PLANETS]):
        refuse_held_spectra(PLANETS)
    refused = []
    for p in PLANETS:
        if not want or p["case"] in want:
            refused += build(p, comp, mass, ars, uvt)
    if refused:
        print("NOT BUILT:\n  " + "\n  ".join(refused))
        raise SystemExit(1)


if __name__ == "__main__":
    main(sys.argv[1:])
