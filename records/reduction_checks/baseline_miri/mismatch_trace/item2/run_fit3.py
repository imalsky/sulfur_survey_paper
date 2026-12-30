"""Fit the published Eureka! light curves of WASP-39b (MIRI LRS, program 2783 obs 1) with Eureka! 1.4 Stage 5.

usage: run_fit.py RUN_DIR FIT [K N] [--setups=NAME,NAME]
  RUN_DIR  output folder; made if absent
  FIT      lsq (least squares only) or short (least squares, then emcee with 1500 steps, 500 of them burn-in)
  K N      fit chunk K of N of the 28 channels. Without them: write the Stage 4 files from the record's light
           curves and fit the white-light curve. Run that first: a setup with its own orbit takes it from its
           own white fit.
  --setups the setups to run, from SETUPS below (default: record,ours)

`record` is the record's Stage 5 control and parameter files as far as Eureka! 1.4 allows. `ours` is the survey's
rules without a ramp (the draft MIRI control files in template_draft/); `ours_ramp` adds the ramp. The
`step_*` setups are `record` with one change each. Every difference from the control files is printed as one named
line. Inputs and gaps: notes.md (Reduction checks: results), "MIRI: fits of the published light curves".
"""

import ast
import csv
import math
import pathlib
import string
import sys
import tomllib
from dataclasses import dataclass
from types import SimpleNamespace

import astraeus.xarrayIO as xrio  # noqa: N813  (Eureka!'s own alias)
import h5py
import numpy as np
from eureka.lib import clipping, logedit
from eureka.lib.readECF import MetaClass
from eureka.S4_generate_lightcurves import generate_LD
from eureka.S5_lightcurve_fitting.s5_fit import fitlc

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/frozen")
ZENODO = (
    PAPER / "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
)
LC_DIR = ZENODO / "Figure1_ExtendedFigure2_WhiteLightcurves_SpectroscopicLightcurves"
ECF_DIR = ZENODO / "Eureka!_ECF_files"
TEMPLATE = PAPER / "records/reduction_checks/baseline_miri/template_draft"
PARAMS_CSV = PAPER / "records/planet_parameters/reduction_params.csv"
TARGETS = PAPER / "code/reduction_pipeline/targets.toml"
LD_DATA = PAPER / "data/reduction_reference_files/exotic_ld_data"
LABEL = "wasp39b_miri_lrs"  # event label of this run
RECORD_STEM = "wasp39b_transit_lrs"  # file stem of the record's control files
PLANET = "WASP-39 b"  # row of PARAMS_CSV
BJD_MINUS_BMJD = 2400000.5  # days
NCHAN = 28  # channels of the record's spectroscopic light curves
WHITE_MAX_UM = 10.0  # upper edge of the survey's white-light band (docs/methods.md Data); its lower edge is 5.0
DEFAULT_SETUPS = ("record", "ours")
FITS = ("lsq", "short")
NWALKERS = 50  # the survey's value (targets.toml defaults); the record's NUTS has none
SHORT_STEPS, SHORT_BURN = 1500, 500
SEED = 1000  # first chunk's seed for Eureka!'s walker start positions
MAX_TIME_DIFF_S = 1e-3  # largest allowed gap between the time axes of the white and spectroscopic files, seconds
SECONDS_PER_DAY = 86400.0
DAY_PER_HOUR = 1.0 / 24.0
TRANSIT_EDGE_FRAC = 0.25  # the survey's mid-transit prior keeps a quarter transit duration clear of each data end
LD_NAMES = ("lin", "quad", "kipping2013", "sqrt", "nonlin_3para", "nonlin_4para")
# Keys of the record's Stage 5 file that Eureka! 1.4 never reads
NO_EFFECT = ("tune", "draws", "chains", "target_accept", "rescale_err")


@dataclass(frozen=True)
class Setup:
    """One way to fit the published curves.

    Attributes
    ----------
    base : str
        "record" (the record's control files) or "survey" (the MIRI template).
    ld : str
        "kipping" (the record's table, free with priors) or "stagger" (quadratic, fixed, ExoTiC-LD).
    orbit : str
        "literature" (t0, inc, a fixed as in the record) or "white" (from the setup's own white-light fit).
    ramp : bool
        Whether the exponential ramp is fitted.
    band : str
        "published" (the 5-12 um white curve) or "survey" (5.0-10.0 um, summed from the channels).
    clip : bool
        Whether Eureka!'s 5 sigma clip is applied on top of the record's masks.
    change : str
        What differs from `record`, in words.
    """

    base: str
    ld: str
    orbit: str
    ramp: bool
    band: str
    clip: bool
    change: str
    trace: bool = False  # add ypos, ywidth from our own Stage 3 series
    tweak: tuple = ()  # template items put back to the record's values (ours_ramp variants)


SETUPS = {
    "record": Setup("record", "kipping", "literature", True, "published", False, "none (the record's files)"),
    "step_ld": Setup("record", "stagger", "literature", True, "published", False, "limb darkening fixed, Stagger"),
    "step_orbit": Setup("record", "kipping", "white", True, "published", False, "t0, inc, a from own white fit"),
    "step_noramp": Setup("record", "kipping", "literature", False, "published", False, "no exponential ramp"),
    "step_band": Setup("record", "kipping", "white", True, "survey", False, "step_orbit with 5.0-10.0 um white"),
    "L1_ld_orbit": Setup("record", "stagger", "white", True, "published", False, "ld+orbit"),
    "L2_ld_orbit_band": Setup("record", "stagger", "white", True, "survey", False, "ld+orbit+band"),
    "L3_ld_orbit_band_clip": Setup("record", "stagger", "white", True, "survey", True, "ld+orbit+band+clip"),
    "L0_noop": Setup("record", "kipping", "literature", True, "published", False, "record rerun (jitter check)"),
    "T_record": Setup("record", "kipping", "literature", True, "published", False, "record + ypos, ywidth (own series)", trace=True),
    "T_ldorbit": Setup("record", "stagger", "white", True, "published", False, "ld+orbit + ypos, ywidth", trace=True),
    "T_ours_ramp": Setup("survey", "stagger", "white", True, "survey", True, "ours_ramp + ypos, ywidth", trace=True),
    "ours": Setup("survey", "stagger", "white", False, "survey", True, "the survey template, line only"),
    "ours_ramp": Setup("survey", "stagger", "white", True, "survey", True, "the survey template plus the ramp"),
    "ov_rp": Setup("survey", "stagger", "white", True, "survey", True, "ours_ramp, rp prior as record", tweak=("rp",)),
    "ov_c": Setup("survey", "stagger", "white", True, "survey", True, "ours_ramp, c0 c1 priors as record", tweak=("c",)),
    "ov_sm": Setup("survey", "stagger", "white", True, "survey", True, "ours_ramp, scatter_mult as record", tweak=("sm",)),
    "ov_all": Setup("survey", "stagger", "white", True, "survey", True, "ours_ramp, rp c sm as record", tweak=("rp", "c", "sm")),
    "ov_noclip": Setup("survey", "stagger", "white", True, "survey", False, "ours_ramp without the 5 sigma clip"),
}


def say(message: str) -> None:
    """Print one line and flush, so a log shows progress."""
    print(message, flush=True)  # noqa: T201


@dataclass(frozen=True)
class Curves:
    """The record's published light curves, in Eureka! Stage 4 units.

    Attributes
    ----------
    time : ndarray [n]
        Mid-integration times, BMJD_TDB.
    wave_mid, half_width : ndarray [28]
        Bin centres and half-widths, um.
    flux, err : ndarray [28, n]
        Bin flux and error, DN per integration; flux is NaN at points the record masked.
    white_flux, white_err : ndarray [n]
        The record's white-light curve (5.0-12.0 um), DN; NaN where masked.
    """

    time: np.ndarray
    wave_mid: np.ndarray
    half_width: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    white_flux: np.ndarray
    white_err: np.ndarray


def ecf_values(text: str) -> dict[str, str]:
    """Return {key: value text} of a control file, comments dropped."""
    out = {}
    for line in text.splitlines():
        body = line.split("#", 1)[0].split()
        if body:
            out[body[0]] = " ".join(body[1:])
    return out


def literal(value: str) -> object:
    """Return a control-file value as a Python object (a bare word stays a string)."""
    try:
        return ast.literal_eval(value)
    except (ValueError, SyntaxError):
        return value


def read_table(path: pathlib.Path) -> dict[str, dict[str, float]]:
    """Return one Eureka! fit table as {parameter: {column: value}}."""
    with path.open() as f:
        return {
            row["Parameter"]: {k: float(v) for k, v in row.items() if k != "Parameter"} for row in csv.DictReader(f)
        }


def read_curves() -> Curves:
    """Read the record's spectroscopic and white-light files; refuse if their units or time axes differ."""
    with (
        h5py.File(LC_DIR / "Eureka!_reduction-spectroscopic-light-curves.h5") as spec,
        h5py.File(LC_DIR / "Eureka!-white-light-curve.h5") as white,
    ):
        for key, unit in (("time_units", "BJD_TDB"), ("f_0000_units", "DN"), ("w_0000_units", "microns")):
            if spec.attrs[key] != unit:
                raise ValueError(f"spectroscopic file: {key} is {spec.attrs[key]!r}, expected {unit!r}")
        if white.attrs["flux_units"] != "DN" or white.attrs["time_units"] != "BJD_TDB":
            raise ValueError("white-light file is not in DN and BJD_TDB")
        gap = np.abs(spec["time"][()] - white["time"][()]).max() * SECONDS_PER_DAY
        if gap > MAX_TIME_DIFF_S:
            raise ValueError(f"the white and spectroscopic time axes differ by {gap:.2e} s, limit {MAX_TIME_DIFF_S} s")
        names = [f"{i:04d}" for i in range(NCHAN)]
        curves = Curves(
            time=spec["time"][()] - BJD_MINUS_BMJD,
            wave_mid=np.array([spec[f"w_{n}"][()] for n in names]),
            half_width=np.array([spec[f"we_{n}"][()] for n in names]),
            flux=np.array([spec[f"f_{n}"][()] for n in names]),
            err=np.array([spec[f"fe_{n}"][()] for n in names]),
            white_flux=white["flux"][()],
            white_err=white["flux_error"][()],
        )
    say(f"read: {NCHAN} channels x {curves.time.size} integrations; time = BJD_TDB - {BJD_MINUS_BMJD} (BMJD_TDB)")
    say(
        f"read: NaN flux -> masked points: {int(np.isnan(curves.flux).sum())} in the channels, "
        f"{int(np.isnan(curves.white_flux).sum())} in the white-light curve"
    )
    say(
        f"read: bin edges = centre -/+ half-width; the two time axes differ by at most {gap:.1e} s (spectroscopic used)"
    )
    return curves


def check_ephemeris(curves: Curves) -> None:
    """Refuse if the record's own ephemeris puts no mid-transit inside the data span."""
    epf = {k: v.split() for k, v in ecf_values((ECF_DIR / f"S5_{RECORD_STEM}_fitpar.epf").read_text()).items()}
    period, t0 = float(epf["per"][0]), float(epf["t0"][0])
    epoch = round((curves.time.mean() - t0) / period)
    mid = t0 + epoch * period
    if not curves.time.min() < mid < curves.time.max():
        raise ValueError(f"the record's ephemeris gives mid-transit {mid:.5f} BMJD, outside {curves.time[[0, -1]]}")
    say(
        f"check: the record's ephemeris gives mid-transit {mid:.5f} BMJD, inside the data ({curves.time[0]:.5f} to "
        f"{curves.time[-1]:.5f})"
    )


def star() -> dict[str, float]:
    """Return the catalogue period, mid-transit, duration, a/R*, inclination, Rp/R* and stellar values of WASP-39 b."""
    with PARAMS_CSV.open() as f:
        rows = [r for r in csv.DictReader(f) if r["pl_name"] == PLANET]
    if len(rows) != 1:
        raise ValueError(f"{PARAMS_CSV}: {len(rows)} rows for {PLANET}, expected 1")
    return {k: float(v) for k, v in rows[0].items() if k != "pl_name"}


def clip_curve(flux: np.ndarray, wave: float, clip: dict[str, object], log: logedit.Logedit) -> tuple[np.ndarray, int]:
    """Return the mask after Eureka!'s own sigma clip of one curve (NaN points stay masked) and the new points."""
    mask = np.isnan(flux)
    _, outliers, _ = clipping.clip_outliers(flux, log, wave, "microns", mask=mask, **clip)
    return mask | outliers, int(np.logical_and(outliers, np.logical_not(mask)).sum())


def exotic_ld(meta: SimpleNamespace, white: bool) -> dict[str, np.ndarray]:
    """Run Eureka!'s own ExoTiC-LD step and return {law name: coefficients [nchan, ncoeff]}."""
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    return dict(zip(LD_NAMES, generate_LD.exotic_ld(meta, spec, None, white=white), strict=True))


def trace_series(time_bmjd: np.ndarray, name: str) -> np.ndarray:
    """Our Stage 3 trace position (centroid_y) or width (centroid_sy) at the record's integration times."""
    import glob
    fn = glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-39b_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5")[0]
    with h5py.File(fn) as f:
        t3, v = f["time"][()], f[name][()]
    idx = np.array([np.argmin(np.abs(t3 - t)) for t in time_bmjd])
    gap = np.abs(t3[idx] - time_bmjd).max() * SECONDS_PER_DAY
    if gap > 1.0:
        raise ValueError(f"trace series: time match off by {gap} s")
    say(f"trace series {name}: matched to the record's times within {gap:.2e} s; mean {np.nanmean(v[idx]):.4f}, sd {np.nanstd(v[idx]):.4f}, nan {int(np.isnan(v[idx]).sum())}")
    return v[idx]


def build_lcdata(curves: Curves, name: str, log: logedit.Logedit) -> xrio.xr.Dataset:
    """Return the Stage 4 light-curve Dataset of one setup.

    The record's masks, channel curves and (band "published") white-light curve as they are. On top of them, as the
    setup asks: the white-light band 5.0-10.0 um from the channel sums, Eureka!'s 5 sigma clip, ExoTiC-LD Stagger LD.
    """
    cfg = SETUPS[name]
    flux, err = curves.flux.copy(), curves.err
    white, white_err = curves.white_flux.copy(), curves.white_err
    low, high = curves.wave_mid - curves.half_width, curves.wave_mid + curves.half_width
    mask = np.isnan(flux)
    mask_white = np.isnan(white)
    s4 = ecf_values((TEMPLATE / "S4.ecf").read_text())
    band = np.ones(NCHAN, dtype=bool)
    if cfg.band == "survey":
        band = curves.wave_mid < WHITE_MAX_UM
        white = np.where(np.isnan(flux[band]).any(axis=0), np.nan, flux[band].sum(axis=0))
        white_err = np.sqrt((err[band] ** 2).sum(axis=0))
        mask_white = np.isnan(white)
        say(
            f"{name}: white-light curve = sum of the {int(band.sum())} channels with centre below {WHITE_MAX_UM} um "
            f"({low[0]:.3f}-{high[band][-1]:.3f} um), NaN where any channel is masked, errors added in quadrature "
            f"(the record's white curve spans 5.0-12.0 um)"
        )
    if cfg.clip:
        clip = {k: literal(s4[k]) for k in ("sigma", "box_width", "maxiters", "boundary", "fill_value")}
        new = [0, 0]
        for i in range(NCHAN):
            mask[i], n = clip_curve(flux[i], curves.wave_mid[i], clip, log)
            new[0] += n
        mask_white, new[1] = clip_curve(white, float(curves.wave_mid[band].mean()), clip, log)
        say(
            f"{name}: sigma {clip['sigma']} clip (box {clip['box_width']}, maxiters {clip['maxiters']}) newly masks "
            f"{new[0]} channel points and {new[1]} white-light points; the record's 4 sigma masks cannot be undone"
        )
    lcdata = xrio.makeLCDA(flux, curves.wave_mid, curves.time, "DN", "microns", "BMJD_TDB", name="data")
    lcerr = xrio.makeLCDA(err, curves.wave_mid, curves.time, "DN", "microns", "BMJD_TDB", name="err")
    lcmask = xrio.makeLCDA(mask, curves.wave_mid, curves.time, "None", "microns", "BMJD_TDB", name="mask")
    lc = xrio.makeDataset({"data": lcdata, "err": lcerr, "mask": lcmask})
    lc.attrs["data_format"] = "eureka"
    for key, values in (("wave_low", low), ("wave_hi", high)):
        lc[key] = (["wavelength"], values)
        lc[key].attrs["wave_units"] = "microns"
    lc["wave_mid"] = (lc.wave_hi + lc.wave_low) / 2
    lc["wave_err"] = (lc.wave_hi - lc.wave_low) / 2
    for key, values, unit in (
        ("flux_white", white, "DN"),
        ("err_white", white_err, "DN"),
        ("mask_white", mask_white, "None"),
    ):
        lc[key] = xrio.makeTimeLikeDA(values, lc.time, unit, lc.time.time_units, key)
        lc[key].attrs["wavelength"] = float(np.mean([low[0], high[band][-1]]))
        lc[key].attrs["wave_units"] = "microns"
    if cfg.trace:
        for key, name_s3 in (("centroid_y", "centroid_y"), ("centroid_sy", "centroid_sy")):
            lc[key] = xrio.makeTimeLikeDA(trace_series(curves.time, name_s3), lc.time, "pixels", lc.time.time_units, key)
    if cfg.ld == "stagger":
        lc = add_limb_darkening(lc, name, s4, low, high, band)
    return lc


def add_limb_darkening(
    lc: xrio.xr.Dataset, name: str, s4: dict[str, str], low: np.ndarray, high: np.ndarray, band: np.ndarray
) -> xrio.xr.Dataset:
    """Add the ExoTiC-LD coefficients of every bin and of the white-light band under Eureka!'s `exotic-ld_*` names."""
    p = star()
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst="miri",
        filter="LRS",
        exotic_ld_grid=s4["exotic_ld_grid"],
        metallicity=p["st_met"],
        teff=p["st_teff"],
        logg=p["st_logg"],
        exotic_ld_direc=str(LD_DATA),
        minmu=literal(s4["minmu"]),
        nspecchan=NCHAN,
        wave_low=low,
        wave_hi=high,
        wave_min=low[0],
        wave_max=high[band][-1],
    )
    say(
        f"{name}: ExoTiC-LD {meta.exotic_ld_grid} grid, Teff {meta.teff:.0f} K, logg {meta.logg}, "
        f"[M/H] {meta.metallicity}, throughput JWST_MIRI_LRS, minmu {meta.minmu}, from {PARAMS_CSV.name}"
    )
    per_bin = exotic_ld(meta, white=False)
    meta.nspecchan = 1  # the white-light band has one value; S4 repeats it on every row
    in_band = exotic_ld(meta, white=True)
    for law in LD_NAMES:
        for suffix, values in (("", per_bin[law]), ("_white", np.repeat(in_band[law], NCHAN, axis=0))):
            lc[f"exotic-ld_{law}{suffix}"] = (["wavelength", f"exotic-ld_{values.shape[1]}"], values)
    say(
        f"{name}: quadratic u1, u2 per bin: first {per_bin['quad'][0].round(4)}, last {per_bin['quad'][-1].round(4)}; "
        f"white band {in_band['quad'][0].round(4)}"
    )
    return lc


def stage4_dir(run: pathlib.Path, setup: str) -> pathlib.Path:
    """Return the folder that holds one setup's Stage 4 files."""
    return run / f"Stage4_{setup}"


def write_stage4(run: pathlib.Path, curves: Curves, names: tuple[str, ...]) -> None:
    """Write the Stage 4 light-curve file and log of each setup; refuse to overwrite."""
    for setup in names:
        folder = stage4_dir(run, setup)
        if folder.exists():
            raise FileExistsError(f"{folder} exists; remove it to start again")
        folder.mkdir(parents=True)
        log = logedit.Logedit(str(folder / f"S4_{LABEL}.log"))
        lc = build_lcdata(curves, setup, log)
        xrio.writeXR(str(folder / f"S4_{LABEL}_LCData.h5"), lc, verbose=False)
        log.closelog()
        say(f"wrote {folder}/S4_{LABEL}_LCData.h5")


def s4_meta(run: pathlib.Path, setup: str) -> MetaClass:
    """Return the Stage 4 metadata Stage 5 reads, built from the record's Stage 3 file and the light curves."""
    folder = stage4_dir(run, setup)
    if not (folder / f"S4_{LABEL}_LCData.h5").exists():
        raise FileNotFoundError(f"no Stage 4 file in {folder}; run `run_fit.py {run} FIT` (no K N) first")
    s3 = ecf_values((ECF_DIR / f"S3_{RECORD_STEM}.ecf").read_text())
    with h5py.File(folder / f"S4_{LABEL}_LCData.h5") as f:
        low, high = f["wave_low"][()], f["wave_hi"][()]
    meta = MetaClass(eventlabel=LABEL)
    meta.topdir = f"{run}/"
    meta.outputdir = f"{folder}/"
    meta.filename_S4_LCData = f"{folder}/S4_{LABEL}_LCData.h5"
    meta.s4_logname = f"{folder}/S4_{LABEL}.log"
    meta.data_format = "eureka"
    meta.inst = "miri"
    meta.photometry = False
    meta.spec_hw = literal(s3["spec_hw"])
    meta.bg_hw = literal(s3["bg_hw"])
    meta.nspecchan, meta.wave_low, meta.wave_hi = NCHAN, low, high
    meta.wave = (low + high) / 2
    meta.wave_min, meta.wave_max = float(low[0]), float(high[-1])
    return meta


def rewrite(text: str, changes: dict[str, tuple[str | None, str]], tag: str) -> str:
    """Return a control file with the listed lines changed, removed or added; print each as a named entry.

    changes maps a key to (new value text, reason); None removes the line.
    """
    out, seen = [], set()
    for line in text.splitlines():
        body = line.split("#", 1)[0].split()
        if not body or body[0] not in changes:
            out.append(line)
            continue
        key, old = body[0], " ".join(body[1:])
        new, reason = changes[key]
        seen.add(key)
        if new is None:
            say(f"{tag}: removed {key} {old}  ({reason})")
        elif " ".join(new.split()) != old:
            say(f"{tag}: {key}  {old}  ->  {new}  ({reason})")
            out.append(f"{key}    {new}")
        else:
            out.append(line)
    for key in changes.keys() - seen:
        new, reason = changes[key]
        if new is None:
            raise KeyError(f"{tag}: cannot remove {key}: it is not in the file")
        say(f"{tag}: added {key} {new}  ({reason})")
        out.append(f"{key}    {new}")
    return "\n".join(out) + "\n"


def fit_changes(fit: str) -> dict[str, tuple[str | None, str]]:
    """Return the Stage 5 ecf keys both setups set from FIT: fitter, sampler length and the lsq settings."""
    out: dict[str, tuple[str | None, str]] = {
        "fit_method": ("[lsq]" if fit == "lsq" else "[emcee]", f"FIT {fit}"),
        "lsq_method": ("Powell", "the survey's lsq settings, also used for the record (its NUTS has none)"),
        "lsq_tol": ("1e-6", "the survey's lsq settings, also used for the record (its NUTS has none)"),
    }
    if fit == "short":
        out |= {
            "lsq_first": ("True", "emcee starts from the least-squares fit"),
            "run_nsteps": (str(SHORT_STEPS), "FIT short"),
            "run_nburn": (str(SHORT_BURN), "FIT short"),
            "run_nwalkers": (str(NWALKERS), "the record's NUTS has no walker count; the survey's value"),
        }
    return out


def orbit_values(run: pathlib.Path, fit: str, name: str, white: bool, curves: Curves) -> dict[str, object]:
    """Return the orbit block of a setup with its own orbit: free in the white-light pass, fixed at its result after."""
    p = star()
    defaults = tomllib.loads(TARGETS.read_text())["defaults"]
    tmin, tmax = np.nanmin(curves.time), np.nanmax(curves.time)
    offset = float(math.floor(tmin))
    if not white:
        orbit = white_orbit(run, fit, name)
        return {
            "orbit_ptype": "'fixed'",
            "time_offset": offset,
            "t0_rel": orbit["t0"],
            "t0_lo": 0,
            "t0_hi": 10,
            "inc_value": orbit["inc"],
            "inc_lo": 0,
            "inc_hi": 90,
            "a_value": orbit["a"],
            "a_lo": 1,
            "a_hi": 100,
        }
    t14 = p["pl_trandur"] * DAY_PER_HOUR
    t0_cat = p["pl_tranmid"] - BJD_MINUS_BMJD
    t0_start = t0_cat + round((0.5 * (tmin + tmax) - t0_cat) / p["pl_orbper"]) * p["pl_orbper"]
    if not tmin + 0.5 * t14 < t0_start < tmax - 0.5 * t14:
        raise ValueError(f"start mid-transit {t0_start:.4f} BMJD is not inside the data {tmin:.4f}-{tmax:.4f}")
    return {
        "orbit_ptype": "'white_fixed'",
        "time_offset": offset,
        "t0_rel": t0_start - offset,
        "t0_lo": tmin - offset + TRANSIT_EDGE_FRAC * t14,
        "t0_hi": tmax - offset - TRANSIT_EDGE_FRAC * t14,
        "inc_value": min(p["pl_orbincl"], defaults["inc_hi"] - 1e-3),
        "inc_lo": defaults["inc_lo"],
        "inc_hi": defaults["inc_hi"],
        "a_value": p["pl_ratdor"],
        "a_lo": defaults["a_lo_frac"] * p["pl_ratdor"],
        "a_hi": defaults["a_hi_frac"] * p["pl_ratdor"],
    }


def white_orbit(run: pathlib.Path, fit: str, name: str) -> dict[str, float]:
    """Return t0 (relative to the time offset), inc and a of a setup's own white-light fit."""
    table_name, column = (
        ("S5_lsq_fitparams_white.csv", "Mean") if fit == "lsq" else ("S5_emcee_fitparams_white.csv", "50th")
    )
    found = sorted((run / name / f"{fit}_white").glob(f"S5_*/ap*_bg*/{table_name}"))
    if len(found) != 1:
        raise FileNotFoundError(
            f"expected one {table_name} under {run}/{name}/{fit}_white, found {found}: run the white fit first"
        )
    table = read_table(found[0])
    say(f"{name}: orbit from {found[0]} column {column}")
    return {k: table[k][column] for k in ("t0", "inc", "a")}


def orbit_lines(values: dict[str, object]) -> dict[str, tuple[str | None, str]]:
    """Return the epf lines of an orbit block, for a record-based setup with its own orbit."""
    why = "own white-light fit instead of the record's fixed literature values"
    out: dict[str, tuple[str | None, str]] = {"time_offset": (f"{values['time_offset']} 'independent'", why)}
    for key, prefix in (("t0", "t0"), ("inc", "inc"), ("a", "a")):
        value = values["t0_rel" if key == "t0" else f"{prefix}_value"]
        lo, hi = values[f"{prefix}_lo"], values[f"{prefix}_hi"]
        out[key] = (f"{value} {values['orbit_ptype']} {lo} {hi} U", why)
    return out


def record_files(
    run: pathlib.Path, fit: str, tag: str, skip: list[int], white: bool, name: str, curves: Curves
) -> pathlib.Path:
    """Write the record's Stage 5 ecf and epf with the forced changes of Eureka! 1.4 and the setup's one step."""
    cfg = SETUPS[name]
    t = f"{name} S5 {tag}"
    folder = run / "ecf" / f"{name}_{tag}"
    folder.mkdir(parents=True)
    ramp = "expramp, " if cfg.ramp else ""
    tr = ", ypos, ywidth" if cfg.trace else ""
    skip_why = "chunk of channels" if not white else "white-light fit only"
    changes = fit_changes(fit) | {
        "run_myfuncs": (
            f"[batman_tr, {ramp}polynomial{tr}]",
            (
                "starry is not in Eureka! 1.4: batman_tr. ypos and ywidth dropped: the record publishes no trace "
                "position or width series" + ("" if cfg.ramp else f"; STEP {name}: ramp removed")
            ),
        ),
        "manual_clip": ("None", "the published curves already have the first 9 of 1779 integrations removed"),
        "ncpu": ("1", "one core"),
        "isplots_S5": ("1", "plots only"),
        "topdir": (f"{run}/", "this run"),
        "inputdir": (f"Stage4_{name}/", "this run"),
        "outputdir": (f"{name}/{tag}/", "this run"),
        "skip_channels": (str(skip), skip_why),
    }
    epf_changes: dict[str, tuple[str | None, str]] = {}
    if not cfg.trace:
        epf_changes = {
            "ypos": (None, "the record publishes no trace position series"),
            "ywidth": (None, "the record publishes no trace width series"),
        }
    if cfg.ld == "kipping":
        rows = np.genfromtxt(ECF_DIR / "WASP39b_KippingLD_spectra.txt")
        if rows.shape != (NCHAN, 2):
            raise ValueError(f"the record's Kipping LD table has shape {rows.shape}, expected ({NCHAN}, 2)")
        ld_white = folder / "ld_white.txt"
        mean_q = rows.mean(axis=0).round(5)
        ld_white.write_text(" ".join(f"{v:.6f}" for v in rows.mean(axis=0)) + "\n")
        changes |= {
            "ld_file": (
                str(ECF_DIR / "WASP39b_KippingLD_spectra.txt"),
                "absolute path; the relative one reads the cwd",
            ),
            "ld_file_white": (
                str(ld_white),
                f"the record's table has no white-light row; mean of its {NCHAN} rows (q1, q2) = {mean_q}",
            ),
        }
    else:
        why = f"STEP {name}: limb darkening fixed, quadratic, ExoTiC-LD Stagger values made in Stage 4"
        changes |= {"use_generate_ld": ("exotic-ld", why), "ld_file": ("None", why)}
        epf_changes |= {
            "limb_dark": ("'quadratic' 'independent'", why),
            "u1": ("0.2 'fixed' 0 1 U", why),
            "u2": ("0.2 'fixed' 0 1 U", why),
        }
    if not cfg.ramp:
        epf_changes |= {"r0": (None, f"STEP {name}: ramp removed"), "r1": (None, f"STEP {name}: ramp removed")}
    if cfg.orbit == "white":
        epf_changes |= orbit_lines(orbit_values(run, fit, name, white, curves))
    elif white:
        epf_changes["rp"] = (
            "0.148 'white_fixed' 0.148 0.05 N",
            "marked so that Eureka! runs its white-light pass; the record's epf has no white-light fit",
        )
    ecf_text = (ECF_DIR / f"S5_{RECORD_STEM}.ecf").read_text()
    for key in NO_EFFECT:
        if key in ecf_values(ecf_text):
            say(f"{t}: {key} {ecf_values(ecf_text)[key]}  (kept; Eureka! 1.4 does not read it)")
    (folder / f"S5_{LABEL}.ecf").write_text(rewrite(ecf_text, changes, t))
    say(
        f"{t}: Rs and Ms of the record's epf are kept; batman_tr in 1.4 does not use them "
        f"(compute_ltt applies to eclipses)"
    )
    epf_text = (ECF_DIR / f"S5_{RECORD_STEM}_fitpar.epf").read_text()
    (folder / f"S5_{RECORD_STEM}_fitpar.epf").write_text(rewrite(epf_text, epf_changes, t))
    return folder


def template_ramp_lines() -> dict[str, tuple[str | None, str]]:
    """Return the ramp lines of the template epf, which it holds as comments (the baseline's priors)."""
    out: dict[str, tuple[str | None, str]] = {}
    for line in (TEMPLATE / "S5.epf").read_text().splitlines():
        body = line.lstrip("# ").split()
        if line.startswith("# r") and body and body[0] in ("r0", "r1"):
            out[body[0]] = (" ".join(body[1:]), "STEP ours_ramp: the template's commented ramp line, switched on")
    if out.keys() != {"r0", "r1"}:
        raise ValueError(f"{TEMPLATE / 'S5.epf'}: expected commented r0 and r1 lines, found {sorted(out)}")
    return out


def ours_files(
    run: pathlib.Path, fit: str, tag: str, skip: list[int], white: bool, name: str, curves: Curves
) -> pathlib.Path:
    """Write the survey's Stage 5 ecf and epf (the MIRI template) for one run and return their folder."""
    cfg = SETUPS[name]
    t = f"{name} S5 {tag}"
    folder = run / "ecf" / f"{name}_{tag}"
    folder.mkdir(parents=True)
    p = star()
    defaults = tomllib.loads(TARGETS.read_text())["defaults"]
    values: dict[str, object] = {
        "ncpu_fit": 1,
        "manual_clip": "None",
        "fit_par": "./S5_fit_par.epf",
        "run_myfuncs": ("[batman_tr, expramp, polynomial" if cfg.ramp else "[batman_tr, polynomial") + (", ypos, ywidth]" if cfg.trace else "]"),
        "nsteps": SHORT_STEPS,
        "nwalkers": defaults["nwalkers"],
        "nburn": SHORT_BURN,
        "topdir": f"{run}/",
        "inputdir": f"Stage4_{name}/",
        "outputdir": f"{name}/{tag}/",
        "period": p["pl_orbper"],
        "rp_start": p["pl_ratror"],
        "rp_rs": p["pl_ratror"],
    } | orbit_values(run, fit, name, white, curves)
    for key, value in values.items():
        say(f"{t}: template value {key} = {value}")
    ecf = string.Template((TEMPLATE / "S5.ecf").read_text()).substitute(values)
    changes = fit_changes(fit) | {
        "skip_channels": (str(skip), "chunk of channels" if not white else "white-light fit only")
    }
    (folder / f"S5_{LABEL}.ecf").write_text(rewrite(ecf, changes, t))
    epf = string.Template((TEMPLATE / "S5.epf").read_text()).substitute(values)
    epf = rewrite(epf, template_ramp_lines(), t) if cfg.ramp else epf
    tw: dict[str, tuple[str | None, str]] = {}
    if cfg.trace:
        epf += "ypos          0.005   'free'  0   0.1  N\nywidth        0.005   'free'  0   10   N\n"
    if "rp" in cfg.tweak:
        tw["rp"] = ("0.148 'free' 0.148 0.05 N", "record rp prior")
    if "c" in cfg.tweak:
        tw["c0"] = ("1.001 'free' 1.001 0.01 N", "record c0")
        tw["c1"] = ("0.0 'free' 0.0 0.01 N", "record c1")
    if "sm" in cfg.tweak:
        tw["scatter_mult"] = ("1.3 'free' 2 1 N", "record scatter_mult")
    if tw:
        epf = rewrite(epf, tw, t)
    (folder / "S5_fit_par.epf").write_text(epf)
    return folder


def run_setup(run: pathlib.Path, name: str, fit: str, chunk: tuple[int, int] | None, curves: Curves) -> None:
    """Fit the white-light curve (no chunk) or one chunk of channels under one setup."""
    k, n = chunk or (0, 1)
    mine = [] if chunk is None else list(range(NCHAN))[k::n]
    skip = [c for c in range(NCHAN) if c not in mine]
    tag = f"{fit}_white" if chunk is None else f"{fit}_chunk{k:02d}"
    if (run / name / tag).exists():
        raise FileExistsError(f"{run / name / tag} exists; remove it to fit again")
    say(f"== {name} ({SETUPS[name].change}) {tag}: channels {mine if chunk else 'none (white-light curve)'}")
    make_files = record_files if SETUPS[name].base == "record" else ours_files
    folder = make_files(run, fit, tag, skip, chunk is None, name, curves)
    np.random.seed(SEED + k)  # noqa: NPY002  (Eureka! draws walker starts from numpy's global generator)
    fitlc(LABEL, ecf_path=f"{folder}/", s4_meta=s4_meta(run, name))


def main() -> None:
    """Run the fits named on the command line."""
    args = [a for a in sys.argv[1:] if not a.startswith("--setups=")]
    names = tuple(next((a[9:] for a in sys.argv[1:] if a.startswith("--setups=")), ",".join(DEFAULT_SETUPS)).split(","))
    if len(args) not in (2, 4) or args[1] not in FITS or not set(names) <= SETUPS.keys():
        raise SystemExit(__doc__)
    run, fit = pathlib.Path(args[0]).resolve(), args[1]
    chunk = (int(args[2]), int(args[3])) if len(args) == 4 else None
    if chunk and not 0 <= chunk[0] < chunk[1] <= NCHAN:
        raise SystemExit(f"K N = {chunk}: need 0 <= K < N <= {NCHAN}")
    curves = read_curves()
    check_ephemeris(curves)
    if chunk is None:
        write_stage4(run, curves, tuple(n for n in names if not stage4_dir(run, n).exists()))
    for name in names:
        run_setup(run, name, fit, chunk, curves)


if __name__ == "__main__":
    main()
