"""Run one Eureka! 1.4 stage of WASP-39b MIRI LRS (2783/1) with the control files of Zenodo record 10055845.

usage: run_stage.py RUN STAGE VARIANT [SEG | K N]
  RUN      folder of one Stage 1 variant: RUN/seg<k>/uncal holds the raw file of segment k (made by the driver)
  STAGE    12 (Stage 1 then Stage 2 of one segment), 3, 4 or 5
  VARIANT  12: a key of S1_VARIANTS (the Stage 1 changes; the run folder name is the variant's own)
           3: a key of S3_ARMS;  4: ARM[+OPTION...] with options from S4_OPTIONS;  5: S4TAG/FIT with FIT a key
           of S5_FITS, or S4TAG/FIT/white for the white-light fit
  SEG      Stage 12 only: segment number 1-9
  K N      Stage 5 only: fit channels K, K+N, K+2N, ... of the 28

Each control file of the record is used as it is. Only keys in the tables below change, and every change is
printed with its reason. Outputs: RUN/seg<k>/Stage1, Stage2; RUN/Stage2_all (links to every calints);
RUN/Stage3_<arm>; RUN/Stage4_<arm>[+opt]; RUN/Stage5_<s4tag>_<fit>/<chunk>.
The CRDS cache folder is read from the environment variable CRDS_PATH, and the variant's context from CRDS_CONTEXT.
"""

import importlib
import os
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
PAPER = HERE.parents[4]  # the repository root, which holds data/ and code/
RECORD = (
    PAPER / "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
)
ECF_DIR = RECORD / "Eureka!_ECF_files"
RECORD_CALINTS = (
    RECORD / "ExtendedFigure1_BackgroundModeling_Subtraction/jw02783001001_04103_00001-seg002_mirimage_calints.fits"
)
DRIVER = PAPER / "code/reduction_pipeline"
STEM = "wasp39b_transit_lrs"  # file stem of the record's control files
LABEL = "wasp39b_miri"  # event label of these runs
NCHAN = 28
STAGES = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
WINDOW_COL0 = 11  # first detector column of the record's xwindow [11,60]: Eureka!'s y index 0 on MIRI
NO_JUMP_SIGCLIP = "1000000"  # integrations a segment would need before jwst 2.0.1 switches to sigma clipping
# Keys Eureka! 1.4 renamed: old key -> (new key, reason)
RENAMED = {
    "ramp_fit_max_cores": ("maximum_cores", "1.4 reads maximum_cores; one core per segment process"),
    "skip_imprint_subtract": ("skip_imprint", "1.4 name of the same key"),
    "skip_msa_flagging": ("skip_msaflagopen", "1.4 name of the same key"),
}
# Keys that change no number: the plot level of each stage
PLOTS = "isplots_S{stage}"
S1_VARIANTS = {
    "rec": {
        "minimum_sigclip_groups": (
            NO_JUMP_SIGCLIP,
            (
                "new key in 1.4: its default 100 switches jwst 2.0.1 to sigma clipping across integrations "
                "(about 200 per segment); the record's jwst 1.8.3 had only the two-point difference"
            ),
        )
    },
    "sig7": {"minimum_sigclip_groups": ("100", "STEP: Eureka! 1.4 default, sigma clipping across integrations")},
    "sig6": {
        "minimum_sigclip_groups": ("100", "STEP: Eureka! 1.4 default, sigma clipping across integrations"),
        "jump_rejection_threshold": ("6.0", "STEP: the survey's threshold"),
    },
    "tp6": {
        "minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record"),
        "jump_rejection_threshold": ("6.0", "STEP: the survey's threshold"),
    },
    "first": {
        "minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record"),
        "skip_firstframe": ("False", "STEP: first group masked too (the record masks the last only)"),
    },
    "nolast": {
        "minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record"),
        "skip_lastframe": ("True", "STEP: last group kept too (the record masks it)"),
    },
    "ctx1045": {"minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record")},
    "g08": {"minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record")},
    "refs1045": {"minimum_sigclip_groups": (NO_JUMP_SIGCLIP, "two-point difference, as the record")},
}
# The CRDS context each Stage 1-2 variant must run under (set by its launcher): ctx1045 is the record's context,
# so its reference files (gain_0008, dark_0096, mask_0033, specwcs_0006) with jwst 2.0.1's code. jwst 2.0.1
# refuses it (no 'sirskernel' type in jwst_1045), so g08 and refs1045 set the record's Stage 1 files by override.
S1_CONTEXT = {"ctx1045": "jwst_1045.pmap"}
CRDS_PATH = os.environ.get("CRDS_PATH")
if not CRDS_PATH:
    raise SystemExit("set CRDS_PATH to the CRDS cache folder (the one that holds references/)")
REFS = pathlib.Path(CRDS_PATH) / "references/jwst/miri"
GAIN_0008 = str(REFS / "jwst_miri_gain_0008.fits")
S1_OVERRIDES = {  # step -> {attribute: reference file}; the record's calints header names these files
    "g08": {"jump": {"override_gain": GAIN_0008}, "ramp_fit": {"override_gain": GAIN_0008}},
    "refs1045": {
        "jump": {"override_gain": GAIN_0008},
        "ramp_fit": {"override_gain": GAIN_0008},
        "dark_current": {"override_dark": str(REFS / "jwst_miri_dark_0096.fits")},
        "dq_init": {"override_mask": str(REFS / "jwst_miri_mask_0033.fits")},
    },
}
# The gain map jwst 2.0.1 uses under jwst_1535 for this exposure. Eureka! 1.4's own CRDS query sends too few
# keywords and gets jwst_miri_gain_0008 (5.5 e-/DN everywhere) instead.
GAIN_0042 = REFS / "jwst_miri_gain_0042.fits"
G42_WHY = "STEP: no gain key, the gain map jwst uses under jwst_1535 (gain_0042)"
# Stage 3 arms: key changes and the repairs to apply
S3_ARMS = {
    "rec": ({}, ()),
    "crds": ({"gain": (None, "STEP: no gain key, Eureka! 1.4 cuts the CRDS map itself")}, ()),
    "gainfix": ({"gain": (None, "STEP: no gain key, CRDS map cut by the driver's repair")}, ("gain",)),
    "both": ({"gain": (None, "STEP: no gain key, CRDS map cut by the driver's repair")}, ("gain", "clip")),
    "g42": ({"gain": (None, G42_WHY), "gainfile": (str(GAIN_0042), G42_WHY)}, ()),
    "g42fix": ({"gain": (None, G42_WHY), "gainfile": (str(GAIN_0042), G42_WHY)}, ("gain",)),
    "g42both": ({"gain": (None, G42_WHY), "gainfile": (str(GAIN_0042), G42_WHY)}, ("gain", "clip")),
    "clip31": ({}, ("clip",)),
    "bg09": ({}, ("bg09",)),
}
SAVE_FLUXDATA_ARMS = ("rec", "crds", "g42fix")  # frames kept for the gain and background checks
# Stage 4 options: key changes, or a wavelength source
S4_OPTIONS = {
    "mad": {"mad_sigma": ("7", "STEP: Eureka! 1.4's column test on (its default)")},
    "oldwave": {},  # the record's wavelength map (specwcs of jwst_1045) instead of jwst_1535's
}
# Stage 5 fits: run_myfuncs, the epf lines removed, and the integrations removed at the start
S5_FITS = {
    "rec": ("[batman_tr, expramp, polynomial, ypos, ywidth]", (), "[[None,9]]"),
    "noyp": ("[batman_tr, expramp, polynomial]", ("ypos", "ywidth"), "[[None,9]]"),
    "trim10": ("[batman_tr, expramp, polynomial, ypos, ywidth]", (), "[[None,10]]"),
    "noyp10": ("[batman_tr, expramp, polynomial]", ("ypos", "ywidth"), "[[None,10]]"),
    "noypR": ("[batman_tr, expramp, polynomial]", ("ypos", "ywidth"), "None"),
    "rp145": ("[batman_tr, expramp, polynomial, ypos, ywidth]", (), "[[None,9]]"),
    "tol10": ("[batman_tr, expramp, polynomial, ypos, ywidth]", (), "[[None,9]]"),
}
LSQ_TOL_WHY = (
    "converged: at the survey's 1e-6 Powell stops up to 110 ppm short in 5-10 um (logs/null_tol8.log); "
    "1e-10 moves 5-10 um by 1.2 ppm rms (logs/null_tol10_vs_tol8.log)"
)
CLIP_WHY = {
    "[[None,9]]": "the record's 9",
    "[[None,10]]": "STEP: 10 integrations, as the paper",
    "None": "the record's published light curves start after its 9",
}
# Null changes of the fit alone (same light curves), to measure how far least squares moves without a cause
S5_NULL = {
    "tol10": ({"lsq_tol": ("1e-10", "NULL: tolerance 10^4 times tighter")}, {}),
    "rp145": ({}, {"rp": ("0.145 'free' 0.148 0.05 N", "NULL: start value of rp 0.145, prior unchanged")}),
}


def say(message: str) -> None:
    """Print one line and flush."""
    print(message, flush=True)  # noqa: T201


def render(source: pathlib.Path, changes: dict[str, tuple[str | None, str]], tag: str) -> str:
    """Return a control file with the listed keys changed, removed (None) or added; print each change."""
    out, seen = [], set()
    for line in source.read_text().splitlines():
        body = line.split("#", 1)[0].split()
        key = body[0] if body else ""
        if key in RENAMED:
            new_key, why = RENAMED[key]
            value = changes.get(new_key, (" ".join(body[1:]), ""))[0]
            say(f"{tag}: {key} {' '.join(body[1:])}  ->  {new_key} {value}  ({why})")
            out.append(f"{new_key}    {value}")
            seen.add(new_key)
            continue
        if key not in changes:
            out.append(line)
            continue
        seen.add(key)
        old = " ".join(body[1:])
        new, why = changes[key]
        if new is None:
            say(f"{tag}: removed {key} {old}  ({why})")
        else:
            if new != old:
                say(f"{tag}: {key} {old}  ->  {new}  ({why})")
            out.append(f"{key}    {new}")
    for key in changes.keys() - seen:
        new, why = changes[key]
        if new is not None:
            say(f"{tag}: added {key} {new}  ({why})")
            out.append(f"{key}    {new}")
    return "\n".join(out) + "\n"


def common(run: pathlib.Path, stage: int, inputdir: str, outputdir: str) -> dict[str, tuple[str | None, str]]:
    """Return the changes every stage makes: folders and plots."""
    out: dict[str, tuple[str | None, str]] = {PLOTS.format(stage=stage): ("1", "plots only")}
    out |= {
        "topdir": (f"{run}/", "this run"),
        "inputdir": (inputdir, "this run"),
        "outputdir": (outputdir, "this run"),
    }
    return out


def newest(folder: pathlib.Path) -> pathlib.Path:
    """Return the newest Eureka! run folder under folder (S<N>_<date>_<label>_run<k>/)."""
    runs = sorted(folder.glob("S[0-9]_*"), key=lambda p: p.stat().st_mtime)
    if not runs:
        raise FileNotFoundError(f"no Eureka! run folder under {folder}")
    return runs[-1]


def stage12(run: pathlib.Path, variant: str, seg: int) -> None:
    """Run Stage 1, then Stage 2, on one segment."""
    want = S1_CONTEXT.get(variant, "jwst_1535.pmap")
    if os.environ.get("CRDS_CONTEXT") != want:
        raise ValueError(f"variant {variant} runs under CRDS_CONTEXT={want}, not {os.environ.get('CRDS_CONTEXT')}")
    seg_dir = run / f"seg{seg}"
    for stage in (1, 2):
        changes = common(
            run,
            stage,
            f"seg{seg}/uncal/" if stage == 1 else str(newest(seg_dir / "Stage1").relative_to(run)) + "/",
            f"seg{seg}/Stage{stage}/",
        )
        if stage == 1:
            changes |= {"maximum_cores": ("'1'", "one core per segment process")}
            changes |= S1_VARIANTS[variant]
        ecf = run / "ecf" / f"seg{seg}" / f"s{stage}"
        ecf.mkdir(parents=True, exist_ok=True)
        text = render(ECF_DIR / f"S{stage}_{STEM}.ecf", changes, f"S{stage} {variant} seg{seg}")
        (ecf / f"S{stage}_{LABEL}.ecf").write_text(text)
        module, name = STAGES[stage]
        if stage == 1 and variant in S1_OVERRIDES:
            set_overrides(importlib.import_module(module), S1_OVERRIDES[variant], f"S1 {variant} seg{seg}")
        getattr(importlib.import_module(module), name)(LABEL, ecf_path=f"{ecf}/")


def set_overrides(s1_process, overrides: dict[str, dict[str, str]], tag: str) -> None:
    """Set reference-file overrides on Eureka!'s Stage 1 steps just before the pipeline runs.

    run_eurekaS1 builds a new ramp_fit step itself and then calls self.run, so the overrides go in at self.run.
    """
    for step, attrs in overrides.items():
        for key, path in attrs.items():
            if not pathlib.Path(path).is_file():
                raise FileNotFoundError(f"{path} (override {step}.{key}) is not in the CRDS cache")
            say(f"{tag}: {step}.{key} = {path}  (STEP: the record's reference file)")
    shipped = s1_process.EurekaS1Pipeline.run

    def run(self, *args, **kwargs):
        for step, attrs in overrides.items():
            for key, path in attrs.items():
                setattr(getattr(self, step), key, path)
        return shipped(self, *args, **kwargs)

    s1_process.EurekaS1Pipeline.run = run


def gather_calints(run: pathlib.Path) -> str:
    """Link every segment's calints into RUN/Stage2_all and return it relative to RUN.

    A run with no segment folders (Stage 3 on the record's own calints) uses its Stage2_all as it is.
    """
    out = run / "Stage2_all"
    if not list(run.glob("seg*")) and list(out.glob("*_calints.fits")):
        return "Stage2_all/"
    out.mkdir(exist_ok=True)
    found = sorted(run.glob("seg*/Stage2/S2_*/*_calints.fits"))
    names = {p.name for p in found}
    if len(found) != len(names) or len(found) != len(list(run.glob("seg*/uncal/*_uncal.fits"))):
        raise FileNotFoundError(f"{len(found)} calints for {len(list(run.glob('seg*/uncal/*')))} segments in {run}")
    for path in found:
        link = out / path.name
        if not link.exists():
            link.symlink_to(path)
    return "Stage2_all/"


def scalar_gain_as_map() -> None:
    """Let Eureka! 1.4 run a scalar `gain` (the record's 3.1 e-/DN).

    1.4's `dn2electrons` builds `xr.DataArray(gain, dims=("y", "x"))` from a 0-d array and stops with
    "different number of dimensions" (it only works for a map). The scalar is handed over as a map of the
    science subarray holding that value in every pixel, which multiplies every pixel by the same number.
    """
    from eureka.S3_data_reduction import bright2flux  # noqa: PLC0415

    shipped = bright2flux.dn2electrons

    def dn2electrons(data, meta, log):
        if meta.gain is None or np.size(meta.gain) > 1:
            return shipped(data, meta, log)
        value = float(np.asarray(meta.gain))
        meta.gain = np.full((data.attrs["mhdr"]["SUBSIZE2"], data.attrs["mhdr"]["SUBSIZE1"]), value)
        log.writelog(f"  Scalar gain {value} handed over as a uniform map", mute=(not meta.verbose))
        try:
            return shipped(data, meta, log)
        finally:
            meta.gain = value

    bright2flux.dn2electrons = dn2electrons


def apply_repairs(repairs: tuple[str, ...]) -> None:
    """Apply the driver's two Eureka! 1.4 repairs and the release-0.9 background rows, as named."""
    if "gain" in repairs or "clip" in repairs:
        sys.path.insert(0, str(DRIVER))
        import reduce  # noqa: PLC0415  (the driver's module, read only)

        if "gain" in repairs:
            reduce.repair_gain_map_cut()
            say("S3: repair_gain_map_cut applied")
        if "clip" in repairs:
            reduce.repair_median_frame_clip()
            say("S3: repair_median_frame_clip applied")
    if "bg09" in repairs:
        from eureka.S3_data_reduction import background  # noqa: PLC0415

        shipped = background.fitbg

        def fitbg(dataim, meta, mask, x1, x2, deg=1, **keywords):
            """Fit from row x2 above the trace (x2 - 1 is s+h+1, the first row release 0.9 used), not x2 + 1."""
            return shipped(dataim, meta, mask, x1, np.asarray(x2) - 1, deg=deg, **keywords)

        background.fitbg = fitbg
        say("S3: background rows above the trace start at s+h+1 (release 0.9), not s+h+2 (1.4)")


def stage3(run: pathlib.Path, arm: str) -> None:
    """Run Stage 3 on all segments at once (the record's nfiles 100)."""
    changes, repairs = S3_ARMS[arm]
    changes = common(run, 3, gather_calints(run), f"Stage3_{arm}/") | changes
    changes |= {"ncpu": (str(len(os.sched_getaffinity(0))), "the CPUs of this process")}
    if arm in SAVE_FLUXDATA_ARMS:
        changes |= {"save_fluxdata": ("True", "keeps the frames for the gain and background checks")}
    ecf = run / "ecf" / f"s3_{arm}"
    ecf.mkdir(parents=True, exist_ok=True)
    (ecf / f"S3_{LABEL}.ecf").write_text(render(ECF_DIR / f"S3_{STEM}.ecf", changes, f"S3 {run.name} {arm}"))
    if changes.get("gain", ("",))[0] is not None:
        scalar_gain_as_map()
        say("S3: the record's scalar gain is handed over as a uniform map (1.4 stops on a scalar)")
    apply_repairs(repairs)
    module, name = STAGES[3]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=f"{ecf}/")


def use_record_wavelengths(s3_ap: pathlib.Path) -> None:
    """Make Stage 4 bin on the record's wavelength map (its calints WAVELENGTH extension, specwcs of jwst_1045).

    Stage 3 sets wave_1d = wave_2d[src_ypos] (s3_reduce.py:339-340), the map in the detector column of the
    trace. That column is WINDOW_COL0 plus the source row Stage 3 logged ("Source position on detector is row
    N"); wave_1d is replaced by the record's map in that column at the same detector rows (Eureka!'s x). The
    jwst_1535 map is the same in every column, so the column cannot be found from it.
    """
    from astropy.io import fits  # noqa: PLC0415
    from eureka.S4_generate_lightcurves import s4_genLC  # noqa: PLC0415

    found = re.findall(r"Source position on detector is row (\d+)", next(s3_ap.glob("S3_*.log")).read_text())
    if len(set(found)) != 1:
        raise ValueError(f"expected one source row in the Stage 3 log of {s3_ap}, found {sorted(set(found))}")
    col = WINDOW_COL0 + int(found[0])
    old_map = fits.getdata(RECORD_CALINTS, "WAVELENGTH")
    shipped = s4_genLC.xrio.readXR

    def read(filename, *args, **kwargs):
        spec = shipped(filename, *args, **kwargs)
        if "wave_1d" in spec and "x" in spec.coords:
            new = spec.wave_1d.values
            spec["wave_1d"].values = old_map[spec.x.values, col]
            dw = spec.wave_1d.values - new
            say(f"S4: wave_1d from the record's map, column {col}; old minus new {np.nanmedian(dw):+.4f} um median")
        return spec

    s4_genLC.xrio.readXR = read


def stage4(run: pathlib.Path, tag: str) -> None:
    """Run Stage 4 on one Stage 3 arm, with the record's file and the named options."""
    arm, *options = tag.split("+")
    changes = common(run, 4, "", f"Stage4_{tag}/")
    changes["mad_sigma"] = ("None", "1.4's column test is new (default 7); the record's 0.9 had none")
    for opt in options:
        changes |= S4_OPTIONS[opt]
    ecf = run / "ecf" / f"s4_{tag}"
    ecf.mkdir(parents=True, exist_ok=True)
    s3_dir = newest(run / f"Stage3_{arm}")
    ap = next(s3_dir.glob("ap*_bg*"))
    changes["inputdir"] = (str(ap.relative_to(run)) + "/", "this run")
    (ecf / f"S4_{LABEL}.ecf").write_text(render(ECF_DIR / f"S4_{STEM}.ecf", changes, f"S4 {run.name} {tag}"))
    if "oldwave" in options:
        use_record_wavelengths(ap)
    module, name = STAGES[4]
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=f"{ecf}/")


def stage5(run: pathlib.Path, spec: str, chunk: tuple[int, int] | None) -> None:
    """Fit by least squares with the record's Stage 5 files: one chunk of channels, or the white-light curve."""
    s4tag, fit, *white = spec.split("/")
    white = bool(white)
    myfuncs, dropped, clip = S5_FITS[fit]
    s4 = newest(run / f"Stage4_{s4tag}")
    ap = next(s4.glob("ap*_bg*"))
    k, n = chunk or (0, 1)
    mine = [] if white else list(range(NCHAN))[k::n]
    tag = "white" if white else f"chunk{k:02d}"
    out = f"Stage5_{s4tag}_{fit}/{tag}/"
    rows = np.genfromtxt(ECF_DIR / "WASP39b_KippingLD_spectra.txt")
    ecf = run / "ecf" / f"s5_{s4tag}_{fit}_{tag}"
    ecf.mkdir(parents=True, exist_ok=True)
    (ecf / "ld_white.txt").write_text(" ".join(f"{v:.6f}" for v in rows.mean(axis=0)) + "\n")
    changes = common(run, 5, str(ap.relative_to(run)) + "/", out)
    changes |= {
        "fit_method": ("[lsq]", "least squares (NUTS is not in Eureka! 1.4, and the brief asks for lsq)"),
        "lsq_method": ("Powell", "the survey's lsq settings"),
        "lsq_tol": ("1e-8", LSQ_TOL_WHY),
        "run_myfuncs": (
            myfuncs,
            "starry is not in Eureka! 1.4: batman_tr" + (" ; STEP: no ypos, ywidth" * bool(dropped)),
        ),
        "manual_clip": (clip, CLIP_WHY[clip]),
        "ncpu": ("1", "one core"),
        "fit_par": (f"./S5_{STEM}_fitpar.epf", "the copy beside this file"),
        "ld_file": (str(ECF_DIR / "WASP39b_KippingLD_spectra.txt"), "absolute path"),
        "ld_file_white": (str(ecf / "ld_white.txt"), "the record's table has no white row: mean of its 28 rows"),
        "skip_channels": (str([c for c in range(NCHAN) if c not in mine]), "chunk of channels"),
    }
    ecf_null, epf_null = S5_NULL.get(fit, ({}, {}))
    changes |= ecf_null
    (ecf / f"S5_{LABEL}.ecf").write_text(render(ECF_DIR / f"S5_{STEM}.ecf", changes, f"S5 {run.name} {spec} {tag}"))
    epf_changes: dict[str, tuple[str | None, str]] = dict.fromkeys(dropped, (None, "STEP: no trace decorrelation"))
    epf_changes |= epf_null
    if white:
        epf_changes["rp"] = ("0.148 'white_fixed' 0.148 0.05 N", "white-light pass only (the record has no white epf)")
    text = render(ECF_DIR / f"S5_{STEM}_fitpar.epf", epf_changes, f"S5 epf {spec} {tag}")
    (ecf / f"S5_{STEM}_fitpar.epf").write_text(text)
    module, name = STAGES[5]
    kwargs = {"s4_meta": record_s4_meta(ap)} if s4tag == "record" else {}
    getattr(importlib.import_module(module), name)(LABEL, ecf_path=f"{ecf}/", **kwargs)


def record_s4_meta(ap: pathlib.Path):
    """Return the Stage 4 metadata Stage 5 needs for the record's light curves, which have no Stage 4 SpecData.

    The same fields as records/reduction_checks/baseline_miri/run_fit.py:349-370 (s4_meta), for this layout.
    """
    import h5py  # noqa: PLC0415
    from eureka.lib.readECF import MetaClass  # noqa: PLC0415

    lcdata = next(ap.glob("*_LCData.h5"))
    with h5py.File(lcdata) as f:
        low, high = f["wave_low"][()], f["wave_hi"][()]
    meta = MetaClass(eventlabel=LABEL)
    meta.topdir = f"{ap.parents[2]}/"
    meta.outputdir = f"{ap}/"
    meta.filename_S4_LCData = str(lcdata)
    meta.s4_logname = str(ap / f"S4_{LABEL}.log")
    meta.data_format = "eureka"
    meta.inst = "miri"
    meta.photometry = False
    meta.spec_hw, meta.bg_hw = 5, 11  # the record's S3 file
    meta.nspecchan, meta.wave_low, meta.wave_hi = NCHAN, low, high
    meta.wave = (low + high) / 2
    meta.wave_min, meta.wave_max = float(low[0]), float(high[-1])
    return meta


def main() -> None:
    """Run the stage named on the command line."""
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    run, stage, variant = pathlib.Path(sys.argv[1]).resolve(), sys.argv[2], sys.argv[3]
    os.chdir(run)
    if stage == "12":
        stage12(run, variant, int(sys.argv[4]))
    elif stage == "3":
        stage3(run, variant)
    elif stage == "4":
        stage4(run, variant)
    elif stage == "5":
        stage5(run, variant, (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) == 6 else None)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
