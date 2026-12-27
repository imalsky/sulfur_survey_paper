"""Render Eureka! control files for one target from targets.toml and run one step of its reduction.

usage:
  reduce.py TARGET DETECTOR stage {1,2,3}      Stages 1-3 of one detector
  reduce.py TARGET DETECTOR s4 {sci,pub}       Stage 4 on the science grid or the published grid
  reduce.py TARGET s5 {sci,pub}                Stage 5 of every detector, channels split over this process's CPUs
  reduce.py s5chunk ECF_DIR LABEL SEED         one Stage 5 process (called by the s5 step)

Each step reads the newest output folder of the step before it. Every setting comes from targets.toml; a
missing key is an error. A target is one visit; its `mode` (G395H, G395M, F322W2, F444W, MIRI_LRS, SOSS) picks
the mode's settings in [defaults.<mode>], its detectors and its templates (templates/<template_set>/).
Stage 5 fixes a/R* and inclination to the planet's shared orbit (planet_orbit.py) and the mid-transit time to the
detector's own (white_fit.py), both read from orbit.json.
"""

import glob
import importlib
import json
import os
import string
import subprocess
import sys
import threading
import time
import tomllib
from pathlib import Path
from typing import NamedTuple

import numpy as np

DRIVER = Path(__file__).resolve().parent
TEMPLATES = DRIVER / "templates"
PAPER = DRIVER.parents[1]
PRODUCTS = PAPER / "data" / "inhouse_reductions"  # one folder per planet
LD_PREFETCH_TIMEOUT_S = 900
# Limb darkening of every target: this ExoTiC-LD grid, interpolated to the host star by prefetch_ld.py and read by
# Eureka! as its custom model (templates/<template_set>/S4.ecf). MPS-ATLAS set 1 (notes.md "Limb-darkening grid").
LD_GRID = "mps1"
LD_MODEL_FILE = f"S4_{LD_GRID}_interpolated_intensity.txt"  # written beside the Stage 4 control file
DISK_POLL_S = 20
MIN_BIN_COVERAGE = 0.5  # fraction of a bin's width the extracted spectrum must cover to keep the bin
BIN_EDGE_DECIMALS = 6  # decimals of the bin edges, in um, as written for Eureka!
# Kept steps per autocorrelation time below which a fit is refused as not sampled. emcee's estimate saturates:
# a chain that does not mix at all (a random walk of 200 steps) still scores 9.5, so the floor is twice that.
# On the spectra of the full rerun the white-light fits have 24-127 and the channels at least 21.
MIN_CHAIN_OVER_TAU = 20.0
# The Eureka! parameters the floor gates, by fit: Rp/R*, plus the orbit where the white light fits it. Every one
# must be in the samples file. The ramp, baseline, step and error-multiplier chains are reported, not gated: on
# WASP-39b MIRI, channels whose r0 and r1 chains are down to 12.7 and 14.5 autocorrelation times at 6,000 steps
# move at most 0.10 sigma in depth at 34,000 (records/reduction_checks/ramp_rule/miri_depth_convergence.log).
CHAIN_GATED = {"white": ("rp", "t0", "a", "inc"), "white_fixed_orbit": ("rp",), "channel": ("rp",)}
S5_NCHUNK = 32  # fixed, so the channel-to-seed mapping does not depend on which CPUs the queue gives a target
STAGE3_COMPLETE = "STAGE3_COMPLETE"  # written into a Stage 3 run folder once that run has finished
# Each mode's Stage 1-3 revision is `stage3_revision` in targets.toml [defaults.<mode>]: raise it with every change
# that alters that mode's Stage 3 products (a setting or a repair). Kept Stage 3 output of another revision is
# refused, so no spectrum is built on it. Settings given as paths are relative to the paper folder (PATH_KEYS).
PATH_KEYS = ("exotic_ld_direc", "sci_bins", "pub_file")
# The settings read outside the templates. A mode's or a visit's table may hold these and the $names of its mode's
# templates; any other key would be ignored, so load_settings refuses it.
DRIVER_KEYS = {
    "a_hi_frac", "a_lo_frac", "a_rs", "crds_context", "eureka_repairs", "feh", "field_stars", "fit_band_um",
    "fixed_orbit", "held_stage3_revisions", "inc", "ld_mode", "logg", "masked_wavelengths_source",
    "masked_wavelengths_um", "min_file_integrations", "mode", "noise_gp", "not_compared", "obs",
    "pass_bar_excluded_source", "pass_bar_excluded_um", "planet", "program", "pub_file", "pub_label", "ramp",
    "ramp_source", "removed_integrations", "rp_check_frac", "sci_bins", "screen_cleared", "segments",
    "soss_background_file", "soss_spectrace_file", "spot_windows", "stage3_revision", "start_trim_s",
    "static_flag_neighbours", "t0_bjd", "t0_start_bjd", "t14_h", "teff", "template_set", "tilt_events", "trace_terms",
    "transit_evidence", "uncal_dir", "unlit_columns", "white_nsteps",
}  # fmt: skip
# A pixel flagged DO_NOT_USE in every integration this close to the trace spoils the depth of its column (notes.md
# "Bad pixels in the extraction"). The columns beside it follow static_flag_neighbours in targets.toml.
STATIC_FLAG_HALF_ROWS = 1
TRACE_SMOOTH_COLUMNS = 21  # running median over the brightest row per column, so one hot pixel cannot move it
DO_NOT_USE = 1  # the jwst data-quality bit
TILT_EVENT_KEYS = {"first_integration", "n_removed", "source"}
SPOT_WINDOW_KEYS = {"start_bmjd", "end_bmjd", "source"}
CLEARED_STEP_KEYS = {"bmjd", "max_sigma", "source"}
STEP_PRIOR = 0.1  # uniform prior bound on the fractional flux step of a tilt event
# An integration whose Stage 4 error falls below this fraction of its channel's median error, in any channel, has a
# broken ramp fit: a whole-frame jump that leaves one group gives a near-zero error, and that point then takes up to
# 1e8 times the weight of the others (WASP-107b SOSS integration 443; notes "SOSS pass-bar trace: WASP-107b").
# Across every visit on disk no other integration goes below 0.908 of its channel's median.
LOW_ERROR_FRAC = 0.5
MAX_LOW_ERROR_INTEGRATIONS = 3  # more than this is not a single bad frame: refused, to be looked at
SECONDS_PER_DAY = 86400.0
# Exponential ramp 1 + r0 exp(-r1 t) (Eureka! expramp, t in days from the first kept integration), fitted on the
# visits whose paper fits one (targets.toml `ramp`). r0 is a fraction of the flux; r1 a rate in 1/day, uniform over
# 5-100/day (a time scale of 4.8 h down to 14 min): the prior of Powell et al. 2024's WASP-39b MIRI fit file
# (Zenodo 10055845, S5_wasp39b_transit_lrs_fitpar.epf), the compared paper. 100 is also the most common upper end
# in the public files (records/planet_selection/ramp_by_paper/). The start values are inside.
RAMP_AMP_BOUND = 0.05
RAMP_RATE_MIN, RAMP_RATE_MAX = 5.0, 100.0
RAMP_AMP_START, RAMP_RATE_START = 1e-4, 30.0
# The Matern-3/2 process of `noise_gp` (Eureka! GP, on time): start, lowest and highest ln variance and ln length in
# days, and the width of the normal priors of the `trace_terms` slopes. Both from Triantafillides et al. 2026 (Zenodo
# 25105532, S5_wasp80b_transit_white_fitpar.epf:59-63).
GP_LN_VARIANCE = (-15, -22, -8)
GP_LN_LENGTH = (-1, -8, 0)
TRACE_TERM_SD = 0.1
WHITE_BASELINE_KEYS = ("noise_gp", "trace_terms", "start_trim_s")  # in orbit.json beside the ramp (check_baseline)
# The Eureka! release every setting, template and repair (`repair_*`) was checked against (`require_repaired_eureka`).
EUREKA_VERSION_REPAIRED = "1.4"
ONE_THREAD = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
CONSTANT_R_RATIO = 201.0 / 199.0  # edge ratio that makes mid/width = 100 exactly for arithmetic-mean mids
STAGE_FUNCS = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
}


def load_targets() -> dict:
    """Return the parsed targets.toml."""
    with open(DRIVER / "targets.toml", "rb") as f:
        return tomllib.load(f)


def detectors(target: str) -> list[str]:
    """Return the sorted detector names (the sub-tables) of a target."""
    t = load_targets()[target]
    return sorted(k for k, v in t.items() if isinstance(v, dict))


def check_settings_read(name: str, template_set: str, keys: set[str]) -> None:
    """Refuse the keys of a mode's or a visit's table that neither the driver nor the mode's templates read."""
    files = [p for p in (TEMPLATES / template_set).iterdir() if p.suffix in (".ecf", ".epf")]
    read = {k for p in files for k in string.Template(p.read_text()).get_identifiers()}
    unread = sorted(keys - read - DRIVER_KEYS - ({"gain_from_stage1"} if "gainfile" in read else set()))
    if unread:
        raise KeyError(
            f"{name}: nothing reads {unread} in this mode (templates/{template_set}, DRIVER_KEYS): "
            "correct the name or remove the line from targets.toml"
        )


def load_settings(target: str, detector: str) -> dict:
    """Merge defaults, the mode's defaults and detector defaults, the target table and its detector sub-table."""
    table = load_targets()
    if target not in table or target in ("defaults", "excluded"):
        raise KeyError(f"target {target!r} not in targets.toml")
    t = dict(table[target])
    dets = {k: t.pop(k) for k in list(t) if isinstance(t[k], dict)}
    if detector not in dets:
        raise KeyError(f"detector {detector!r} not in targets.toml for {target}; known: {sorted(dets)}")
    d = table["defaults"]
    if t["mode"] not in d:
        raise KeyError(f"{target}: mode {t['mode']!r} has no [defaults.{t['mode']}] table in targets.toml")
    mode = d[t["mode"]]
    s = {k: v for k, v in d.items() if not isinstance(v, dict)}
    s.update({k: v for k, v in mode.items() if not isinstance(v, dict)})
    s.update(mode[detector])
    s.update(t)
    s.update(dets[detector])
    check_settings_read(
        f"{target} {detector}",
        s["template_set"],
        {k for k in (*mode, *t) if not isinstance(mode.get(k), dict)} | {*mode[detector], *dets[detector]},
    )
    s["target"], s["detector"] = target, detector
    if not s["pub_file"] and not s["not_compared"]:
        raise ValueError(
            f"{target} {detector}: pub_file is empty, so there is no published table to compare with: name one, or "
            "give the reason in not_compared"
        )
    for key in PATH_KEYS:
        if s[key] and not s[key].startswith("R100:"):
            s[key] = str(PAPER / s[key])
    s["label"] = f"{target.lower().replace('-', '')}_{detector}"
    for e in s["tilt_events"]:
        if set(e) != TILT_EVENT_KEYS or min(e["first_integration"], e["n_removed"]) < 1 or not e["source"].strip():
            raise ValueError(
                f"{target}: tilt event {e} needs first_integration and n_removed (both 1 or more) "
                f"and a source, and nothing else"
            )
    for e in s["removed_integrations"]:
        if set(e) != TILT_EVENT_KEYS or e["first_integration"] < 0 or e["n_removed"] < 1 or not e["source"].strip():
            raise ValueError(
                f"{target}: removed integrations {e} need first_integration (0 or more), n_removed "
                f"(1 or more) and a source, and nothing else"
            )
    for w in s["spot_windows"]:
        if set(w) != SPOT_WINDOW_KEYS or not w["start_bmjd"] < w["end_bmjd"] or not w["source"].strip():
            raise ValueError(
                f"{target}: spot window {w} needs start_bmjd < end_bmjd (BMJD_TDB) and a source, and nothing else"
            )
    for c in s["screen_cleared"]:
        if set(c) != CLEARED_STEP_KEYS or not c["max_sigma"] > 0 or not c["source"].strip():
            raise ValueError(
                f"{target}: cleared screen step {c} needs bmjd (BMJD_TDB), max_sigma (above 0) and a "
                f"source, and nothing else"
            )
    for key in ("masked_wavelengths", "pass_bar_excluded"):
        if any(len(r) != 2 or not r[0] < r[1] for r in s[f"{key}_um"]):
            raise ValueError(f"{target} {detector}: {key}_um {s[f'{key}_um']} must be [lowest, highest] pairs in um")
        if s[f"{key}_um"] and not s[f"{key}_source"].strip():
            raise ValueError(
                f"{target} {detector}: {key}_um needs a {key}_source: the paper or record behind "
                f"these wavelengths on this visit"
            )
    if s["ramp"] and not s["ramp_source"].strip():
        raise ValueError(
            f"{target}: ramp = true needs a ramp_source: the paper, section or control-file line that "
            f"fits the ramp on this visit"
        )
    return s


def topdir_of(target: str) -> Path:
    """Return the product folder of a target."""
    return PRODUCTS / target


def revision_of(target: str) -> int:
    """Return the Stage 1-3 revision of a target's mode."""
    return load_settings(target, detectors(target)[0])["stage3_revision"]


def held_revisions_of(target: str) -> list[int]:
    """Return the older Stage 1-3 revisions a target's spectrum may still have."""
    return load_settings(target, detectors(target)[0])["held_stage3_revisions"]


def dir_bytes(path: Path) -> int:
    """Return the size in bytes of the files under a folder, leaving out any it cannot stat."""
    total = 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total


def stage3_is_current(run: str, revision: int) -> bool:
    """Return True when a Stage 3 run folder finished under the mode's Stage 1-3 recipe of this revision."""
    try:
        rec = stage3_record(run)
    except (FileNotFoundError, json.JSONDecodeError):
        return False
    return (
        isinstance(rec, dict) and rec.get("stage3_revision") == revision and isinstance(rec.get("masked_columns"), list)
    )


def stage3_record(run: str) -> dict:
    """Return the STAGE3_COMPLETE record (JSON) of a Stage 3 run folder."""
    return json.loads((Path(run) / STAGE3_COMPLETE).read_text())


def static_dq_columns(calints: list[str], xwindow: list[int], ywindow: list[int], neighbours: int) -> list[int]:
    """Return the Stage 3 window's columns that the static-flag rule masks, as Stage 2 array indices (Eureka!'s x).

    A column is masked when a pixel within STATIC_FLAG_HALF_ROWS rows of the trace is flagged DO_NOT_USE in every
    integration of the visit, and so are `neighbours` columns on each side of it. The trace row of a column is the
    brightest row of the summed images, smoothed along the columns. At a window edge the filter mirrors the columns
    inside, so an edge column cannot outvote its neighbours. "Column" is the dispersion axis, from the SCI header's
    DISPAXIS: 1 (NIRSpec) along array columns, in xwindow; 2 (MIRI LRS) along array rows, in ywindow, the rule
    then runs on the transposed images and returns detector rows, which is how Eureka! labels MIRI's x.
    """
    from astropy.io import fits
    from scipy.ndimage import median_filter

    always, total, n_int, axes = None, 0.0, 0, set()
    for path in calints:
        with fits.open(path) as hdul:
            dispaxis = hdul["SCI"].header.get("DISPAXIS")
            if dispaxis not in (1, 2):
                raise ValueError(
                    f"{path}: DISPAXIS {dispaxis!r} in the SCI header, not 1 or 2; the static-flag rule "
                    "needs the dispersion axis: check that the file is a jwst Stage 2 spectrum"
                )
            axes.add(dispaxis)
            flagged = (hdul["DQ"].data & DO_NOT_USE) > 0
            sci = hdul["SCI"].data
            if dispaxis == 2:
                flagged, sci = np.swapaxes(flagged, 1, 2), np.swapaxes(sci, 1, 2)
            n_int += flagged.shape[0]
            always = flagged.all(axis=0) if always is None else always & flagged.all(axis=0)
            total = total + np.nansum(np.where(flagged, 0.0, sci), axis=0)
    if n_int == 0:
        raise ValueError(
            f"the static-flag rule has no integration to read in the Stage 2 files {calints}; run Stage 2 again"
        )
    if len(axes) != 1:
        raise ValueError(f"the Stage 2 files {calints} disagree on DISPAXIS ({sorted(axes)}); run Stage 2 again")
    lo, hi = xwindow if axes == {1} else ywindow
    trace = median_filter(np.argmax(total[:, lo:hi], axis=0), size=TRACE_SMOOTH_COLUMNS, mode="mirror")
    rows = np.arange(always.shape[0])[:, None]
    near = np.abs(rows - trace[None, :]) <= STATIC_FLAG_HALF_ROWS
    bad = lo + np.flatnonzero((always[:, lo:hi] & near).any(axis=0))
    return sorted({int(c + d) for c in bad for d in range(-neighbours, neighbours + 1) if lo <= c + d < hi})


def newest_dir(topdir: Path, detector: str, folder: str, revision: int | None = None) -> str:
    """Return the newest run folder of one step, relative to topdir. A Stage 3 folder needs the mode's revision."""
    runs = sorted(glob.glob(str(topdir / detector / folder / "S*_*")), key=os.path.getmtime)
    if not runs:
        raise FileNotFoundError(f"no output under {topdir / detector / folder}; run that step first")
    if folder == "Stage3" and revision is None:
        raise ValueError("a Stage 3 folder is read only against its mode's stage3_revision; pass it")
    if folder == "Stage3" and not os.path.exists(os.path.join(runs[-1], STAGE3_COMPLETE)):
        raise FileNotFoundError(
            f"newest Stage 3 run {runs[-1]} has no {STAGE3_COMPLETE} file: it did not finish. "
            f"Move it aside or rerun Stage 3"
        )
    if folder == "Stage3" and not stage3_is_current(runs[-1], revision):
        raise RuntimeError(
            f"newest Stage 3 run {runs[-1]} was made under an older Stage 1-3 recipe (the mode is "
            f"at revision {revision}): reduce the target again from raw data"
        )
    return os.path.relpath(runs[-1], topdir) + "/"


def bin_edges(spec: str) -> tuple[np.ndarray, np.ndarray]:
    """Return the lower and upper bin edges (um) from a (mid, full width) text file, a published csv or 'R100:lo:hi'."""
    if spec.startswith("R100:"):
        lo_um, hi_um = (float(x) for x in spec.split(":")[1:])
        n = int(np.floor(np.log(hi_um / lo_um) / np.log(CONSTANT_R_RATIO)))
        edges = lo_um * CONSTANT_R_RATIO ** np.arange(n + 1)
        return edges[:-1], edges[1:]
    if spec.endswith(".csv"):
        import pandas as pd

        t = pd.read_csv(spec)
        return t["wave_low"].to_numpy(float), t["wave_hig"].to_numpy(float)
    mid, width = np.loadtxt(spec, usecols=(0, 1), unpack=True)
    return mid - 0.5 * width, mid + 0.5 * width


def in_fit_band(band: list[float], lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Return a mask of the bins (edges in um) wholly inside a mode's `fit_band_um` ([lo, hi] um; [] keeps all)."""
    if not band:
        return np.ones(lo.shape, dtype=bool)
    if len(band) != 2 or not band[0] < band[1]:
        raise ValueError(f"fit_band_um {band} in targets.toml must be [] or [lowest, highest] in um")
    tol = 10.0**-BIN_EDGE_DECIMALS  # edges are written to this precision
    return (lo >= band[0] - tol) & (hi <= band[1] + tol)


def stage3_columns(topdir: Path, stage3: str, detector: str) -> tuple[np.ndarray, np.ndarray]:
    """Return the detector column and wavelength (um) of each spectrum point of a Stage 3 run's one SpecData file."""
    import h5py

    spec = glob.glob(str(topdir / stage3 / "*" / "S3_*_SpecData.h5"))
    if len(spec) != 1:
        raise FileNotFoundError(f"expected one Stage 3 SpecData file for {detector}, found {spec}")
    with h5py.File(spec[0], "r") as f:
        return np.asarray(f["x"][:]), np.asarray(f["wave_1d"][:], dtype=np.float64)


def in_published_mask(s: dict, wave: np.ndarray) -> np.ndarray:
    """Return a mask of the wavelengths (um) in the visit's `masked_wavelengths_um` (its paper's or record's masks)."""
    ranges = np.asarray(s["masked_wavelengths_um"], dtype=np.float64).reshape(-1, 2)
    return ((wave[:, None] >= ranges[:, 0]) & (wave[:, None] <= ranges[:, 1])).any(axis=1)


def write_bins(s: dict, topdir: Path, variant: str, masked: list[int]) -> tuple[str, float, float]:
    """Write the Eureka! `wave_input` file for one grid; drop bins the extracted spectrum barely covers.

    A bin covered for less than MIN_BIN_COVERAGE of its width is dropped (printed): its depth would be labelled
    at a wavelength it does not sample. So is a bin outside the mode's `fit_band_um` (MIRI LRS: methods.md "Data").
    A bin whose every column lies in the visit's published mask (`masked_wavelengths_um`) is dropped (printed); a
    kept bin whose columns are all in `masked` is an error. Overlapping bins are allowed only on the published grid,
    whose edges for some papers come from rounded archive bandwidths.
    """
    lo, hi = bin_edges(s["sci_bins"] if variant == "sci" else s["pub_file"])
    if variant == "sci" and np.any(lo[1:] < hi[:-1] - 1e-6):
        raise ValueError(f"science bins {s['sci_bins']} overlap")
    x, wave_x = stage3_columns(topdir, newest_dir(topdir, s["detector"], "Stage3", s["stage3_revision"]), s["detector"])
    used = np.logical_not(np.isin(x, masked))
    wave = np.sort(wave_x)
    half_pix = 0.5 * np.median(np.diff(wave))
    covered = np.clip(np.minimum(hi, wave[-1] + half_pix) - np.maximum(lo, wave[0] - half_pix), 0.0, None) / (hi - lo)
    keep = covered >= MIN_BIN_COVERAGE
    for a, b, c in zip(lo[~keep], hi[~keep], covered[~keep]):
        print(f"{s['detector']} {variant}: dropped bin {a:.4f}-{b:.4f} um, {c:.0%} covered by data")
    outside = keep & np.logical_not(in_fit_band(s["fit_band_um"], lo, hi))
    for a, b in zip(lo[outside], hi[outside], strict=True):
        print(f"{s['detector']} {variant}: dropped bin {a:.4f}-{b:.4f} um, outside the fit band {s['fit_band_um']}")
    keep &= np.logical_not(outside)
    if not keep.any():
        raise ValueError(f"{s['detector']} {variant}: no bin is covered by the extracted spectrum")
    # the guard below reads the edges as Eureka! will: rounded as in the file
    lo, hi = np.round(lo[keep], BIN_EDGE_DECIMALS), np.round(hi[keep], BIN_EDGE_DECIMALS)
    if variant == "sci":
        # a grid read as centre and width can miss a shared edge by one rounding step: the next lower edge is taken
        step = 10.0**-BIN_EDGE_DECIMALS
        hi[:-1] = np.where(np.abs(lo[1:] - hi[:-1]) < 1.5 * step, lo[1:], hi[:-1])
    # Eureka!'s Stage 4 (s4_genLC.py) compares its float32 wavelengths with each edge in float32: a column on an
    # edge to 6 decimals falls in the bin it picks only when membership is decided at that precision
    w32, lo32, hi32 = wave_x.astype(np.float32), lo.astype(np.float32), hi.astype(np.float32)
    in_bin = (w32 >= lo32[:, None]) & (w32 < hi32[:, None])
    published = in_bin.any(axis=1) & np.logical_not((in_bin & np.logical_not(in_published_mask(s, wave_x))).any(axis=1))
    for a, b in zip(lo[published], hi[published], strict=True):
        print(
            f"{s['detector']} {variant}: dropped bin {a:.4f}-{b:.4f} um, every column in the published mask "
            f"{s['masked_wavelengths_um']}"
        )
    gap = [(a, b) for a, b, n in zip(lo, hi, in_bin.sum(axis=1), strict=True) if n == 0]
    if gap:
        raise ValueError(f"{s['detector']} {variant}: the bins {gap} (um) hold no detector column; widen those bins")
    lo, hi = lo[np.logical_not(published)], hi[np.logical_not(published)]
    empty = [(a, b) for a, b in zip(lo, hi) if not np.any(used & (w32 >= np.float32(a)) & (w32 < np.float32(b)))]
    if empty:
        raise ValueError(
            f"{s['detector']} {variant}: every column of the bins {empty} (um) is masked, by the static-flag rule or "
            f"by masked_wavelengths_um {s['masked_wavelengths_um']}; widen those bins or review the rule"
        )
    if lo.size < 2:  # Eureka! 1.4 reads a one-row wave_input as scalars, then fails (s4_genLC.py lines 212-214)
        raise ValueError(
            f"{s['detector']} {variant}: {lo.size} bins remain after the cuts above and Eureka! needs 2 "
            f"or more; review masked_wavelengths_um {s['masked_wavelengths_um']} or the grid"
        )
    path = topdir / s["detector"] / f"bins_{variant}.txt"
    np.savetxt(path, np.column_stack([lo, hi]), fmt=f"%.{BIN_EDGE_DECIMALS}f")
    return str(path), float(lo.min()), float(hi.max())


def stage1_gain_file(stage2_dir: Path) -> str:
    """Return the gain file jwst used in Stage 1 (R_GAIN of the Stage 2 files), as a path in the CRDS cache."""
    from astropy.io import fits
    from crds import locate_file

    files = sorted(glob.glob(str(stage2_dir / "*calints.fits")))
    if not files:
        raise FileNotFoundError(f"no Stage 2 file in {stage2_dir} to read the gain file from; run Stage 2 first")
    names = {fits.getval(path, "R_GAIN") for path in files}
    if len(names) != 1:
        raise ValueError(
            f"the Stage 2 files in {stage2_dir} name the gain files {sorted(names)}, not one; "
            "run Stages 1-2 again under one CRDS context"
        )
    path = locate_file(names.pop().removeprefix("crds://"), "jwst")
    if not Path(path).is_file():
        raise FileNotFoundError(
            f"the gain file {path} that Stage 1 used is not in the CRDS cache; set CRDS_PATH as run_queue.py does"
        )
    return path


def check_segment_lengths(uncal: list[str], minimum: int) -> None:
    """Refuse a Stage 1 file of fewer integrations than `min_file_integrations` (targets.toml)."""
    from astropy.io import fits

    if not uncal:
        raise FileNotFoundError("no uncal file for Stage 1; download the visit first")
    for path in uncal:
        head = fits.getheader(path)
        n = head["INTEND"] - head["INTSTART"] + 1
        if n < minimum:
            raise ValueError(
                f"{path} holds {n} integrations, fewer than min_file_integrations = {minimum}: jwst's "
                "jump step would use the two-point difference on it, not clipping across integrations "
                '(extensive_methods.md "Where a setting comes from"). No rule covers a short file '
                "yet: list the visit under [[excluded]] in targets.toml until the maintainer sets one"
            )


def render(s: dict, stage: int, topdir: Path, ecf_dir: Path, variant: str = "") -> None:
    """Write the control file of one stage (Stage 4: and its bin file) from the target's template into ecf_dir."""
    det = s["detector"]
    values = dict(s, topdir=str(topdir) + "/")
    if stage <= 3:  # the extraction window: SOSS has none here, its Stages 1-3 run in soss_stage123.py
        values.update(
            xwindow=str(s["xwindow"]),
            ywindow=str(s["ywindow"]),
        )
        if "ignore_low" in s:  # a mode whose Stage 1 masks no trace has none
            values["ignore_low"] = "None" if s["ignore_low"] < 0 else str(s["ignore_low"])
    if stage == 1:
        values.update(inputdir=s["uncal_dir"] + "/", outputdir=f"{det}/Stage1/")
    elif stage in (2, 3):
        values.update(inputdir=newest_dir(topdir, det, f"Stage{stage - 1}"), outputdir=f"{det}/Stage{stage}/")
        if stage == 3 and s["gain_from_stage1"]:
            values["gainfile"] = stage1_gain_file(topdir / values["inputdir"])
    else:
        stage3 = newest_dir(topdir, det, "Stage3", s["stage3_revision"])
        masked = stage3_record(str(topdir / stage3))["masked_columns"]
        if s["masked_wavelengths_um"]:
            x, wave = stage3_columns(topdir, stage3, det)
            masked = sorted(set(masked) | set(x[in_published_mask(s, wave)].tolist()))
        values.update(
            inputdir=stage3,
            outputdir=f"{det}/Stage4_{variant}/",
            mask_columns=str(masked),
            custom_si_grid=str(ecf_dir / LD_MODEL_FILE),
        )
        values["wave_input"], values["white_wave_min"], values["white_wave_max"] = write_bins(
            s, topdir, variant, masked
        )
    ecf_dir.mkdir(parents=True, exist_ok=True)
    text = string.Template((TEMPLATES / s["template_set"] / f"S{stage}.ecf").read_text()).substitute(values)
    (ecf_dir / f"S{stage}_{s['label']}.ecf").write_text(text)


def check_ld_rows(model: Path, bins: Path) -> None:
    """Refuse a limb-darkening band whose centre has no row of the stellar model within LD_MAX_ROW_DISTANCE_UM."""
    from ld_repairs import LD_MAX_ROW_DISTANCE_UM  # noqa: PLC0415  (Stage 4 only: see run_stage)

    rows = np.loadtxt(model, skiprows=2, usecols=0)
    lo, hi = np.loadtxt(bins, unpack=True, ndmin=2)
    mid = 0.5 * (lo + hi)  # each bin's own band (repair_ld_bands)
    distance = np.abs(rows[:, None] - mid).min(axis=0)
    far = distance > LD_MAX_ROW_DISTANCE_UM
    if far.any():
        raise ValueError(
            f"{bins}: the stellar model {model.name} has no row within {LD_MAX_ROW_DISTANCE_UM} um of the "
            f"bins centred at {mid[far].round(4).tolist()} um (nearest rows {distance[far].round(3).tolist()} "
            "um away), so their limb darkening would come from another wavelength; cut those bins"
        )


def log_stage(topdir: Path, rec: dict, t_start: float, peak: int) -> None:
    """Append a finished step's record, with its wall time and folder sizes, to stage_log.jsonl and print it."""
    rec.update(wall_s=round(time.time() - t_start, 1), peak_topdir_bytes=peak, end_topdir_bytes=dir_bytes(topdir))
    with open(topdir / "stage_log.jsonl", "a") as f:
        f.write(json.dumps(rec) + "\n")
    print("STAGE_DONE", rec, flush=True)


def run_with_disk_poll(topdir: Path, func, rec: dict) -> None:
    """Run func while sampling the size of topdir every DISK_POLL_S for its peak, then log the step."""
    peak = [dir_bytes(topdir)]
    stop = threading.Event()

    def poll():
        while not stop.wait(DISK_POLL_S):
            peak[0] = max(peak[0], dir_bytes(topdir))

    thread = threading.Thread(target=poll, daemon=True)
    thread.start()
    t0 = time.time()
    try:
        func()
    finally:
        stop.set()
        thread.join()
    log_stage(topdir, rec, t0, max(peak[0], dir_bytes(topdir)))


def require_repaired_eureka() -> None:
    """Refuse any installed Eureka! release other than EUREKA_VERSION_REPAIRED."""
    import eureka

    if eureka.__version__ != EUREKA_VERSION_REPAIRED:
        raise RuntimeError(
            f"Eureka! {eureka.__version__} is installed, and the templates, settings and the "
            f"repairs in reduce.py are checked against {EUREKA_VERSION_REPAIRED}: run with the "
            f"Eureka! {EUREKA_VERSION_REPAIRED} Python (CLAUDE.md), or check them against the new "
            "release"
        )


def repair_gain_map_cut() -> None:
    """Cut the CRDS gain map at the science subarray, as the jwst pipeline does.

    Eureka!'s `dn2electrons` starts the cut at `SUBSTRT_science - SUBSTRT_gain + 1`. Both keywords count from 1, so
    the map lands one row and one column off and a good pixel gets its neighbour's gain. jwst's
    `reffile_utils.get_subarray_model` uses the plain difference, and Eureka! does too after 1.4. A gain given as
    `meta.gain` skips the shipped cut, so the map is cut here and handed over that way.
    """
    from astropy.io import fits
    from eureka.S3_data_reduction import bright2flux

    require_repaired_eureka()
    shipped = bright2flux.dn2electrons
    if getattr(shipped, "cuts_gain_map", False):
        return

    def dn2electrons(data, meta, log):
        if meta.gain is not None:
            raise ValueError(
                f"gain = {meta.gain} is set in the Stage 3 control file; remove it: the gain is the CRDS map"
            )
        if meta.gainfile is None:
            meta.gainfile = bright2flux.retrieve_ancil(data.attrs["filename"], "gain")
        science, gain_header = data.attrs["mhdr"], fits.getheader(meta.gainfile)
        ny, nx = science["SUBSIZE2"], science["SUBSIZE1"]
        y0 = science["SUBSTRT2"] - gain_header["SUBSTRT2"]
        x0 = science["SUBSTRT1"] - gain_header["SUBSTRT1"]
        gain = fits.getdata(meta.gainfile)[max(y0, 0) : y0 + ny, max(x0, 0) : x0 + nx]
        if y0 < 0 or x0 < 0 or gain.shape != (ny, nx):
            raise ValueError(
                f"the gain map {meta.gainfile} does not cover the science subarray: start row {y0}, "
                f"column {x0}, size {ny} x {nx}, cut {gain.shape}"
            )
        log.writelog(f"  Gain map {meta.gainfile} cut at row {y0}, column {x0}", mute=(not meta.verbose))
        meta.gain = gain
        try:
            return shipped(data, meta, log)
        finally:
            meta.gain = None

    dn2electrons.cuts_gain_map = True
    bright2flux.dn2electrons = dn2electrons


def repair_median_frame_clip() -> None:
    """Make Eureka!'s median-frame outlier test (`median_thresh`) work on a row that holds a masked pixel.

    `optspex.get_clean` clips each row with `np.ma.median` and `np.ma.std`. astropy passes those an array with NaN
    at the masked pixels, so the row's bounds are NaN and nothing in it is flagged. Every row of a NIRSpec frame
    holds a masked pixel, so the test changes no pixel, and a hot or dead pixel stays in the extraction profile,
    where the extraction cannot reject it. astropy's named statistics ignore NaN, so every row is tested and the
    call's five passes all act (as shipped, a clipped pixel became NaN and stopped the test after one pass).
    Checked with the gain map cut right (`repair_gain_map_cut`): a misplaced gain looks like a bad pixel.
    """
    from astropy.stats import sigma_clip
    from eureka.S3_data_reduction import optspex

    require_repaired_eureka()
    if not hasattr(optspex, "sigma_clip"):
        raise RuntimeError("eureka's optspex no longer imports sigma_clip: the median-frame repair acts on nothing")

    def nan_aware_clip(data, **kwargs):
        kwargs.update(cenfunc="median", stdfunc="std")
        return sigma_clip(data, **kwargs)

    optspex.sigma_clip = nan_aware_clip


def run_stage(target: str, det: str, stage: int, variant: str = "") -> None:
    """Run Eureka! Stage 1-4 of one detector: write its control file, install the repairs, run the step."""
    require_repaired_eureka()
    s = load_settings(target, det)
    if stage <= 3 and s["mode"] == "SOSS":
        raise ValueError(f"{target}: SOSS Stages 1-3 run in soss_stage123.py (exoTEDRF), not in Eureka!")
    if variant == "pub" and s["not_compared"]:
        print(f"{target} {det}: not compared ({s['not_compared']}), so no published grid")
        return
    topdir = topdir_of(target)
    ecf_dir = topdir / "ecf" / det / (f"s{stage}_{variant}" if variant else f"s{stage}")
    if stage == 4:
        ecf_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                sys.executable,
                "-I",
                str(DRIVER / "prefetch_ld.py"),
                s["exotic_ld_direc"],
                LD_GRID,
                str(s["feh"]),
                str(s["teff"]),
                str(s["logg"]),
                s["ld_mode"],
                str(ecf_dir / LD_MODEL_FILE),
            ],
            check=True,
            timeout=LD_PREFETCH_TIMEOUT_S,
        )
    if stage == 1:
        check_segment_lengths(
            sorted(glob.glob(str(topdir / s["uncal_dir"] / f"*_{det}_uncal.fits"))), s["min_file_integrations"]
        )
    render(s, stage, topdir, ecf_dir, variant)
    if stage == 4:
        check_ld_rows(ecf_dir / LD_MODEL_FILE, topdir / det / f"bins_{variant}.txt")
    modname, func = STAGE_FUNCS[stage]
    fn = getattr(importlib.import_module(modname), func)
    if stage == 3 and s["eureka_repairs"]:  # the two repairs are proven on NIRSpec only (extensive_methods.md)
        repair_gain_map_cut()
        repair_median_frame_clip()
    if stage == 3 and s["mode"] == "MIRI_LRS":
        from miri_sky import repair_miri_background  # noqa: PLC0415  (as ld_repairs below)

        repair_miri_background()
    if stage == 3 and s["template_set"] == "nircam":
        from nircam_rows import repair_row_noise  # noqa: PLC0415  (as ld_repairs below)

        repair_row_noise(s["unlit_columns"])
    if stage == 4:
        # Imported here, not at the top: the Stage 5 chunks run this file with -I, which leaves its folder off sys.path.
        from ld_repairs import repair_ld_bands, repair_ld_integration  # noqa: PLC0415  (see above)

        repair_ld_bands()
        repair_ld_integration()
    rec = {"target": target, "detector": det, "stage": stage, "variant": variant}
    before = set(glob.glob(str(topdir / det / f"Stage{stage}" / "S*_*")))
    run_with_disk_poll(topdir, lambda: fn(s["label"], ecf_path=str(ecf_dir) + "/"), rec)
    if stage == 3:
        new = set(glob.glob(str(topdir / det / "Stage3" / "S*_*"))) - before
        if len(new) != 1:
            raise RuntimeError(f"Stage 3 of {target} {det} made {len(new)} new run folders ({sorted(new)}), expected 1")
        rec["stage3_revision"] = s["stage3_revision"]
        calints = sorted(glob.glob(str(topdir / newest_dir(topdir, det, "Stage2") / "*calints.fits")))
        rec["masked_columns"] = static_dq_columns(calints, s["xwindow"], s["ywindow"], s["static_flag_neighbours"])
        print(
            f"{target} {det}: the static-flag rule masks {len(rec['masked_columns'])} columns (detector rows on "
            f"MIRI): {rec['masked_columns']}"
        )
        (Path(new.pop()) / STAGE3_COMPLETE).write_text(json.dumps(rec) + "\n")


def lc_file(topdir: Path, det: str, variant: str) -> str:
    """Return the Stage 4 light-curve file of one detector and grid."""
    found = glob.glob(str(topdir / newest_dir(topdir, det, f"Stage4_{variant}") / "*" / "S4_*_LCData.h5"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one Stage 4 {variant} LCData file for {det}, found {found}")
    return found[0]


def low_error_integrations(topdir: Path, det: str) -> list[int]:
    """Find the integrations of one detector with a near-zero error.

    An integration is listed when its error, in any channel or the white light, is under LOW_ERROR_FRAC of the
    median over time. Every Stage 4 grid on disk is read, so the white fit and both grids remove the same ones.
    """
    import h5py

    low: set[int] = set()
    for variant in ("sci", "pub"):
        if not (topdir / det / f"Stage4_{variant}").is_dir():
            print(f"{det}: no Stage4_{variant} grid to check for near-zero errors", flush=True)
            continue
        with h5py.File(lc_file(topdir, det, variant), "r") as f:
            # A point Eureka! masked (every column of its bin bad) has an error of 0 and is left out of the fit
            # anyway, so it is not a broken ramp fit.
            errs = [
                np.where(np.atleast_2d(f[m][:]) != 0, np.nan, np.atleast_2d(np.asarray(f[e][:], dtype=np.float64)))
                for e, m in (("err", "mask"), ("err_white", "mask_white"))
            ]
        for e in errs:
            ratio = e / np.nanmedian(e, axis=1, keepdims=True)
            low.update(int(i) for i in np.flatnonzero(np.any(ratio < LOW_ERROR_FRAC, axis=0)))
    if len(low) > MAX_LOW_ERROR_INTEGRATIONS:
        raise ValueError(
            f"{det}: {len(low)} integrations {sorted(low)[:20]} have an error under {LOW_ERROR_FRAC} of "
            f"their channel's median, more than {MAX_LOW_ERROR_INTEGRATIONS}; look at their ramps "
            "before any fit"
        )
    return sorted(low)


def removed_ranges(s: dict, topdir: Path, t: np.ndarray) -> tuple[list[list[int]], np.ndarray]:
    """Return the integration ranges [first, last + 1] left out of every fit of a detector, and the mask of the others.

    They are the integrations of each tilt event, the start trim (`start_trim_s`, elapsed time from the first
    integration), the spot-crossing windows (`spot_windows`, BMJD_TDB), the integrations a paper removed for another
    reason (`removed_integrations`) and any integration with a near-zero error (`low_error_integrations`).
    """
    det = s["detector"]
    events = s["tilt_events"]
    clips = [[e["first_integration"], e["first_integration"] + e["n_removed"]] for e in events]
    n_trim = int(np.count_nonzero(t - t[0] < s["start_trim_s"] / SECONDS_PER_DAY))
    if s["start_trim_s"] > 0:
        clips.append([0, n_trim])
    clips += [[e["first_integration"], e["first_integration"] + e["n_removed"]] for e in s["removed_integrations"]]
    for w in s["spot_windows"]:
        inside = np.flatnonzero((t >= w["start_bmjd"]) & (t <= w["end_bmjd"]))
        if inside.size == 0:
            raise ValueError(f"{det}: spot window {w} holds no integration of the light curve; check its BMJD_TDB")
        clips.append([int(inside[0]), int(inside[-1]) + 1])
    low = low_error_integrations(topdir, det)
    if low:
        print(f"{det}: removed integrations {low}, error under {LOW_ERROR_FRAC} of the channel median", flush=True)
    clips += [[i, i + 1] for i in low]
    beyond = [c for c in clips if c[1] > t.size]
    if beyond:
        raise ValueError(
            f"{det}: removed integrations {beyond} run past the light curve's {t.size} integrations; "
            "check first_integration and n_removed in targets.toml"
        )
    kept = np.ones(t.size, dtype=bool)
    for a, b in clips:
        kept[a:b] = False
    if not kept.any():
        raise ValueError(f"{det}: the trims, tilt events and windows of targets.toml remove every integration")
    first_kept = int(np.argmax(kept))
    early = [e for e in events if e["first_integration"] < first_kept]
    if early:
        raise ValueError(
            f"{det}: tilt events {early} start before the first kept integration {first_kept}, so all the "
            "data fitted lie after the step; drop the event or the trim"
        )
    return clips, kept


def render_s5(s: dict, topdir: Path, variant: str, tag: str, skip: list[int], fit: dict, step_sizes: list) -> Path:
    """Write the Stage 5 control files of one detector into ecf/<det>/s5_<tag>/ and return that folder.

    fit holds the orbit block of the parameter file (orbit_ptype, t0_rel, inc_value, a_value and their bounds),
    time_offset, rp_start and rp_ptype, and `ramp`: None, or the start of the exponential ramp's rate r1
    (RAMP_RATE_START in white light, the white-light median in the channels); r0 and r1 are free in every fit.
    step_sizes are the start values of the flux step of each tilt event in targets.toml: each event is one step
    at its first integration, and its integrations are removed, with those `removed_ranges` lists.
    """
    import h5py

    det = s["detector"]
    ecf_dir = topdir / "ecf" / det / f"s5_{tag}"
    ecf_dir.mkdir(parents=True, exist_ok=True)
    events = s["tilt_events"]
    if len(step_sizes) != len(events):
        raise ValueError(f"{det}: {len(step_sizes)} step sizes for {len(events)} tilt events in targets.toml")
    with h5py.File(lc_file(topdir, det, variant), "r") as f:
        t = np.asarray(f["time"][:], dtype=np.float64)
    clips, kept = removed_ranges(s, topdir, t)
    first_kept = int(np.argmax(kept))  # Eureka!'s step time counts from here (StepModel, after manual_clip)
    ramp = fit["ramp"]
    funcs = ["batman_tr", "polynomial"] + (["expramp"] if ramp else []) + (["step"] if events else [])
    funcs += (["ypos", "ywidth"] if s["trace_terms"] else []) + (["GP"] if s["noise_gp"] else [])
    values = dict(
        s,
        **fit,
        topdir=str(topdir) + "/",
        ncpu_fit=1,
        fit_par="./S5_fit_par.epf",
        inputdir=newest_dir(topdir, det, f"Stage4_{variant}"),
        outputdir=f"{det}/Stage5_{tag}/",
        run_myfuncs="[" + ",".join(funcs) + "]",
        manual_clip=str(clips) if clips else "None",
    )
    text = string.Template((TEMPLATES / s["template_set"] / "S5.ecf").read_text()).substitute(values)
    text += f"\nskip_channels {skip}\n"
    (ecf_dir / f"S5_{s['label']}.ecf").write_text(text)
    epf = string.Template((TEMPLATES / s["template_set"] / "S5.epf").read_text()).substitute(values)
    if ramp:
        epf += (
            "\n# Exponential ramp, listed per visit with its paper (targets.toml ramp_source); r0 and r1 free.\n"
            f"r0           {RAMP_AMP_START}   'free'   {-RAMP_AMP_BOUND}   {RAMP_AMP_BOUND}   U\n"
            f"r1           {ramp['r1']:.6e}   'free'   {RAMP_RATE_MIN}   {RAMP_RATE_MAX}   U\n"
        )
    if events:
        epf += "\n# Tilt events (targets.toml): a flux step from the first listed integration on, its size free.\n"
        for i, (e, size) in enumerate(zip(events, step_sizes)):
            # The event's integrations are removed, so any step time inside them gives the same model: fitting it
            # would change nothing.
            epf += (
                f"step{i}        {size:.6e}   'free'   {-STEP_PRIOR}   {STEP_PRIOR}   U\n"
                f"steptime{i}    {t[e['first_integration']] - t[first_kept]:.8f}   'fixed'   0   10   U\n"
            )
    if s["trace_terms"]:
        epf += "\n# Linear terms in the trace's position and width.\n"
        epf += "".join(f"{k}   0.0   'free'   0.0   {TRACE_TERM_SD}   N\n" for k in ("ypos", "ywidth"))
    if s["noise_gp"]:
        epf += "\n# Matern-3/2 process on time: ln variance and ln length in days.\n"
        for name, (start, lo, hi) in (("A", GP_LN_VARIANCE), ("m", GP_LN_LENGTH)):
            epf += f"{name}   {start}   'free'   {lo}   {hi}   U\n"
    (ecf_dir / "S5_fit_par.epf").write_text(epf)
    return ecf_dir


def check_baseline(s: dict, o: dict) -> None:
    """Refuse a detector's orbit.json entry whose baseline settings are not the ones targets.toml lists now."""
    b = o.get("baseline", {})
    if "source" not in b:
        raise KeyError(
            f"{s['target']} {s['detector']}: orbit.json has no ramp setting from targets.toml (made "
            "before the ramp was listed per visit); rerun white_fit.py"
        )
    if b["ramp"] != s["ramp"]:
        raise ValueError(
            f"{s['target']} {s['detector']}: orbit.json was fitted with ramp = {b['ramp']}, "
            f"targets.toml now says {s['ramp']}; rerun white_fit.py"
        )
    changed = [k for k in WHITE_BASELINE_KEYS if b.get(k) != s[k]]
    if changed:
        raise ValueError(
            f"{s['target']} {s['detector']}: orbit.json was fitted with { ({k: b.get(k) for k in changed}) }, "
            f"targets.toml now says { ({k: s[k] for k in changed}) }; rerun white_fit.py"
        )
    if s["ramp"] and not (isinstance(b["source"], str) and b["source"].strip()):
        raise ValueError(f"{s['target']} {s['detector']}: orbit.json has a ramp with no source; rerun white_fit.py")
    if s["ramp"] and not RAMP_RATE_MIN < b["r1"] < RAMP_RATE_MAX:  # also refuses NaN
        raise ValueError(
            f"{s['target']} {s['detector']}: orbit.json ramp rate r1 = {b['r1']} is not inside "
            f"({RAMP_RATE_MIN}, {RAMP_RATE_MAX}) per day; rerun white_fit.py"
        )


def needs_sampler(s: dict) -> bool:
    """Return whether a detector's published bins need Stage 5's sampler.

    least_squares_fit.py holds a line in time and flux steps only: no ramp, noise process or trace terms.
    """
    return bool(s["ramp"] or s["noise_gp"] or s["trace_terms"])


def channel_fit(s: dict, orbit: dict) -> dict:
    """Return the parameter-file values of a channel fit: the orbit fixed at this detector's white-light fit.

    With a ramp, r1 starts at its white-light median and is free, as r0 is.
    """
    o = orbit["detectors"][s["detector"]]
    check_baseline(s, o)
    ramp = {"r1": o["baseline"]["r1"]} if s["ramp"] else None
    return {
        "ramp": ramp,
        "orbit_ptype": "'fixed'",
        "time_offset": o["time_offset"],
        "t0_rel": o["t0_bmjd"] - o["time_offset"],
        "t0_lo": 0,
        "t0_hi": 10,
        "inc_value": o["inc"],
        "inc_lo": 0,
        "inc_hi": 90,
        "a_value": o["a_rs"],
        "a_lo": 1,
        "a_hi": 100,
        "rp_start": o["rp"],
        "rp_ptype": "'free'",
    }


class ChainLength(NamedTuple):
    """Kept steps per walker over integrated autocorrelation times.

    The gated pair is the shortest over the gated parameters, which MIN_CHAIN_OVER_TAU reads; the ungated pair is
    the shortest over the others, reported only (None when every parameter is gated); per_parameter holds them all.
    """

    chain_over_tau: float
    slowest_gated: str
    ungated_chain_over_tau: float | None
    slowest_ungated: str | None
    per_parameter: dict[str, float]


def chain_over_tau(samples_file: str, nwalkers: int, nkept: int, gated: tuple[str, ...]) -> ChainLength:
    """Return the chain lengths of a saved Eureka! emcee chain, in integrated autocorrelation times.

    nkept is the number of steps kept per walker (steps less burn-in); the file must hold nwalkers * nkept samples.
    gated is the fit's entry of CHAIN_GATED; each of its parameters must have a chain in the file.
    """
    import emcee
    import h5py

    with h5py.File(samples_file, "r") as f:
        names = [k for k in f if k != "sample"]
        flat = np.stack([np.asarray(f[k][:], dtype=np.float64) for k in names], axis=1)
    missing = [g for g in gated if g not in names]
    if missing:
        raise ValueError(
            f"{samples_file}: no chain of the gated {missing} among {names}; the fit did not free "
            f"them, so its parameter file is not the driver's for this fit"
        )
    if flat.shape[0] != nwalkers * nkept:
        raise ValueError(
            f"{samples_file}: {flat.shape[0]} samples, not {nwalkers} walkers x {nkept} kept steps; "
            f"Eureka! dropped walkers or the chain settings changed after the fit"
        )
    chain = flat.reshape(-1, nwalkers, flat.shape[1])  # emcee's flat chain: step by step, walkers within a step
    tau = emcee.autocorr.integrated_time(chain, tol=0)
    bad = [f"{n} {t}" for n, t in zip(names, tau, strict=True) if not (np.isfinite(t) and t > 0)]
    if bad:  # NaN or infinity would pass every "ratio < floor" test; such a parameter is a failed fit, gated or not
        raise ValueError(
            f"{samples_file}: autocorrelation times {bad} are not finite and positive; a parameter never moved"
        )
    ratios = {n: float(chain.shape[0] / t) for n, t in zip(names, tau, strict=True)}
    slow = min((r, n) for n, r in ratios.items() if n in gated)
    ungated = [(r, n) for n, r in ratios.items() if n not in gated]
    slow_u = min(ungated) if ungated else (None, None)
    return ChainLength(slow[0], slow[1], slow_u[0], slow_u[1], ratios)


def run_s5(target: str, variant: str) -> None:
    """Fit every spectroscopic channel of every detector, one process per CPU, channels dealt round-robin.

    The published grid is fitted only for the compared detectors with an exponential ramp: compare.py fits the
    others by least squares (least_squares_fit.py).
    """
    require_repaired_eureka()  # before any control file is written; each chunk checks again
    topdir = topdir_of(target)
    orbit = json.loads((topdir / "orbit.json").read_text())
    if "planet_orbit" not in orbit:
        raise ValueError(f"{topdir / 'orbit.json'} holds each detector's own orbit; run planet_orbit.py on the planet")
    dets = detectors(target)
    if variant == "pub":
        settings = {d: load_settings(target, d) for d in dets}
        dets = [d for d, s in settings.items() if needs_sampler(s) and not s["not_compared"]]
        if not dets:
            print(f"{target}: no exponential ramp, so compare.py fits the published bins by least squares", flush=True)
            return
    old = [str(topdir / det / f"Stage5_{variant}") for det in dets if (topdir / det / f"Stage5_{variant}").exists()]
    if old:
        raise FileExistsError(f"earlier Stage 5 output {old} would mix with this run's; move it aside first")
    jobs = []  # (settings, channel)
    for det in dets:
        nch = len(np.atleast_2d(np.loadtxt(topdir / det / f"bins_{variant}.txt")))
        s = load_settings(target, det)
        jobs += [(s, ch, nch) for ch in range(nch)]
    cpus = sorted(os.sched_getaffinity(0))  # the queue pins each target to its lane's CPUs
    nproc = min(S5_NCHUNK, len(jobs))
    procs = []
    t0 = time.time()
    for k in range(nproc):
        mine = jobs[k::nproc]
        by_det: dict[str, list[int]] = {}
        for s, ch, nch in mine:
            by_det.setdefault(s["detector"], []).append(ch)
        cmds = []
        for det, chans in by_det.items():
            s = load_settings(target, det)
            nch = next(n for ss, _, n in jobs if ss["detector"] == det)
            skip = [c for c in range(nch) if c not in chans]
            ecf_dir = render_s5(
                s,
                topdir,
                variant,
                f"{variant}/chunk{k:02d}",
                skip,
                channel_fit(s, orbit),
                orbit["detectors"][det]["steps"],
            )
            cmds.append(f"{sys.executable} -I {DRIVER / 'reduce.py'} s5chunk {ecf_dir} {s['label']} {1000 + k}")
        log = open(topdir / "logs" / f"s5_{variant}_chunk{k:02d}.log", "w")
        procs.append(
            (
                k,
                subprocess.Popen(
                    ["taskset", "-c", str(cpus[k % len(cpus)]), "/bin/bash", "-c", " && ".join(cmds)],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    env=dict(os.environ, **ONE_THREAD),
                ),
            )
        )
    failed = [k for k, p in procs if p.wait() != 0]
    if failed:
        raise RuntimeError(f"Stage 5 {variant}: chunks {failed} failed; see {topdir / 'logs'}")
    for det in dets:
        nch = len(np.atleast_2d(np.loadtxt(topdir / det / f"bins_{variant}.txt")))
        found = glob.glob(
            str(topdir / det / f"Stage5_{variant}" / "chunk*" / "S5_*" / "*" / "S5_emcee_fitparams_ch*.csv")
        )
        if len(found) != nch:
            raise RuntimeError(f"Stage 5 {variant} {det}: {len(found)} fitted channels, expected {nch}")
    log_stage(
        topdir,
        {"target": target, "detector": "all", "stage": 5, "variant": variant, "nproc": nproc},
        t0,
        dir_bytes(topdir),
    )


def run_s5_chunk(ecf_dir: str, label: str, seed: str) -> None:
    """Fit the channels of one Stage 5 control-file folder in this process, with numpy seeded from `seed`."""
    require_repaired_eureka()
    np.random.seed(int(seed))  # Eureka! draws its walker start positions from numpy's global generator
    from eureka.S5_lightcurve_fitting.s5_fit import fitlc

    fitlc(label, ecf_path=ecf_dir + "/")


def main() -> None:
    """Run the step named on the command line (usage in the module docstring)."""
    a = sys.argv[1:]
    if a[0] == "s5chunk":
        run_s5_chunk(*a[1:4])
    elif a[1] == "s5":
        (topdir_of(a[0]) / "logs").mkdir(parents=True, exist_ok=True)
        run_s5(a[0], a[2])
    elif a[2] == "stage" and a[3] in ("1", "2", "3"):
        run_stage(a[0], a[1], int(a[3]))
    elif a[2] == "s4" and a[3] in ("sci", "pub"):
        run_stage(a[0], a[1], 4, a[3])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
