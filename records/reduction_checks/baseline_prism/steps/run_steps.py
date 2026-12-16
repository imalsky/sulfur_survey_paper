"""Fit the record's WASP-39b PRISM light curves (Zenodo 17295045) with four time baselines, least squares only.

usage: run_steps.py RUN_DIR [K N STRIDE] [--setups=NAME,NAME] [--orbit=record] [--ramp-start=white]
  RUN_DIR     output folder, made if absent; gets a link Stage4 -> the record's published Stage 4 folder
  K N STRIDE  fit chunk K of N of every STRIDE-th of the 293 channels, t0, inc and a fixed at the setup's own
              white-light least-squares result (--orbit=record: at the record's emcee white-light means, as the
              replica rung0 did). Without them: the white-light fit of each setup, no channel.
  --setups    names from SETUPS (default: all four); --ramp-start=white: channel r0, r1 start at own white values

Each setup is the record's Stage 5 ecf and epf with only the baseline changed; every change is printed as one named
line. The Stage 4 metadata is built here from the record's Stage 4 control file and light-curve file, so the
record's pickled Meta_Save.dat (an untrusted download) is never loaded. Run with `python -I`: it reads files under
data/published_spectra/raw/.
"""

import csv
import gzip
import pathlib
import shutil
import sys
from dataclasses import dataclass

import batman.transitmodel
import h5py
from eureka.lib.readECF import MetaClass
from eureka.S5_lightcurve_fitting.s5_fit import fitlc

PAPER = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper")
RECORD = PAPER / "data/published_spectra/raw/zenodo_17295045_WASP-39b_PRISM_Schleich2025/unpacked"
PUBLISHED = PAPER / "scratch/baseline_prism/published"  # the record's Stage 4 and Stage 5 output folders, as unpacked
S4_SUBDIR = "S4_2024-02-27_wasp39b_nirspec_prism_run1/ap6_bg9"
S5_PUBLISHED = PUBLISHED / "Stage5/S5_2024-04-29_wasp39b_nirspec_prism_run2/ap6_bg9"
RAMP_TEMPLATE = pathlib.Path(__file__).with_name("ramp_template_S5.epf")  # the only template with ramp lines (commented)
LABEL = "wasp39b_nirspec_prism"
SPEC_HW, BG_HW = 6, 9  # the record's aperture and background half-widths (its folder name ap6_bg9), pixels
NCHANNEL = 293  # channels of the record's Stage 4 light curves
ORBIT = ("t0", "inc", "a")
WHITE_START = ("rp", *ORBIT, "c0", "c1", "r0", "r1")  # parameters a setup's `start` sets in its white-light fit
# batman's step-size search wants a model error between 0.99 and 1 ppm and raises after 1000 bisections. Below
# rp = 0.0102 even its coarsest step is under 0.99 ppm, so it never ends (batman_fac_check.log); Powell's first line
# search in the white-light fit tries rp = 0.0102. There the finest step is used: more accurate, counted, printed.
FINEST_FAC = 5.0e-4  # batman's lower bound of the integration step-size factor
GET_FAC = batman.transitmodel.TransitModel._get_fac
FAC_FALLBACKS: list[float] = []  # rp of each model evaluated with FINEST_FAC; printed and cleared after each fit


@dataclass(frozen=True)
class Setup:
    """One baseline form: whether c2 and the exponential ramp (r0, r1) are fitted, and where the fit starts.

    start names the setup whose white-light fit gives the start values (priors unchanged): of every parameter it
    fitted in the white-light fit (c2 starts at 0 as in the record), of r0 and r1 in the channel fits. None: the
    record's and the template's start values.
    """

    quadratic: bool
    ramp: bool
    start: str | None = None


SETUPS = {
    "record": Setup(quadratic=True, ramp=False),
    "line": Setup(quadratic=False, ramp=False),
    "line_ramp": Setup(quadratic=False, ramp=True),
    # Started from the template's ramp (r0 0, r1 14), or from line_ramp's r0 and r1 alone, Powell stops at the r1
    # prior edge with a chi-square above both record's and line_ramp's (bic_white.log: quad_ramp_template_start,
    # quad_ramp_ramp_start). Here it starts at line_ramp's white-light solution with c2 = 0.
    "quad_ramp": Setup(quadratic=True, ramp=True, start="line_ramp"),
}


def say(message: str) -> None:
    """Print one line and flush, so a log shows progress."""
    print(message, flush=True)  # noqa: T201


def get_fac_or_finest(model: batman.transitmodel.TransitModel) -> float | None:
    """Return batman's own step-size factor, or FINEST_FAC (counted) where its search does not converge."""
    try:
        return GET_FAC(model)
    except Exception as err:
        if "Convergence failure" not in str(err):
            raise
        FAC_FALLBACKS.append(float(model.rp))
        return FINEST_FAC


def ramp_lines() -> dict[str, str]:
    """Return {name: value text} of the commented r0 and r1 lines of the PRISM ramp template, comments dropped."""
    out = {}
    for line in RAMP_TEMPLATE.read_text().splitlines():
        body = line.lstrip("# ").split("#", 1)[0].split()
        if line.startswith("#") and body and body[0] in ("r0", "r1"):
            out[body[0]] = " ".join(body[1:])
    if out.keys() != {"r0", "r1"}:
        raise ValueError(f"{RAMP_TEMPLATE}: expected commented r0 and r1 lines, found {sorted(out)}")
    return out


def rewrite(text: str, changes: dict[str, tuple[str | None, str]], tag: str) -> str:
    """Return a control file with the listed lines changed, removed or added; print each as a named line.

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
    for key in sorted(changes.keys() - seen):
        new, reason = changes[key]
        if new is None:
            raise KeyError(f"{tag}: cannot remove {key}: it is not in the file")
        say(f"{tag}: added {key} {new}  ({reason})")
        out.append(f"{key}    {new}")
    return "\n".join(out) + "\n"


def values_from(table: pathlib.Path, names: tuple[str, ...]) -> dict[str, str]:
    """Return the Mean-column text of the named parameters of one fit table."""
    with table.open() as f:
        found = {row["Parameter"]: row["Mean"] for row in csv.DictReader(f) if row["Parameter"] in names}
    if found.keys() != set(names):
        raise ValueError(f"{table}: has {sorted(found)}, expected {names}")
    return found


def own_white_table(run: pathlib.Path, name: str) -> pathlib.Path:
    """Return the white-light least-squares table of one setup; refuse if it is missing or not unique."""
    found = sorted((run / name / "white").glob("S5_*/ap*_bg*/S5_lsq_fitparams_white.csv"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one white-light table under {run / name / 'white'}, found {found}")
    return found[0]


def write_files(
    run: pathlib.Path, name: str, tag: str, mine: list[int], orbit: str | None, ramp_white: bool
) -> pathlib.Path:
    """Write the record's Stage 5 ecf and epf with this setup's baseline; return their folder."""
    cfg = SETUPS[name]
    t = f"{name} {tag}"
    folder = run / "ecf" / f"{name}_{tag}"
    folder.mkdir(parents=True)
    funcs = "[batman_tr, expramp, polynomial]" if cfg.ramp else "[batman_tr,polynomial]"
    skip = [c for c in range(NCHANNEL) if c not in mine]
    ecf = {
        "run_myfuncs": (funcs, f"BASELINE {name}" if cfg.ramp else "same functions as the record"),
        "fit_method": ("[lsq]", "least squares only"),
        "ncpu": ("1", "one core"),
        "isplots_S5": ("0", "no plots; changes no number"),
        "topdir": (f"{run}/", "this run"),
        "inputdir": (f"Stage4/{S4_SUBDIR}/", "the record's own Stage 4 light curves"),
        "outputdir": (f"{name}/{tag}/", "this run"),
        "fit_par": (f"./S5_fit_par_{LABEL}.epf", "this run's copy"),
        "skip_channels": (str(skip), "white-light fit only" if not mine else "this chunk's channels"),
    }
    epf: dict[str, tuple[str | None, str]] = {}
    if not cfg.quadratic:
        epf["c2"] = (None, f"BASELINE {name}: no quadratic term")
    if cfg.ramp:
        template = ramp_lines()
        for key, line in template.items():
            epf[key] = (line, f"BASELINE {name}: the commented {key} line of {RAMP_TEMPLATE.name}, switched on")
    epf_text = (RECORD / "control_files_Stage5" / f"S5_fit_par_{LABEL}.epf").read_text()
    start_from = cfg.start or (name if ramp_white else None)
    if start_from:
        record_lines = {b[0]: " ".join(b[1:]) for ln in epf_text.splitlines() if (b := ln.split("#", 1)[0].split())}
        start = values_from(own_white_table(run, start_from), ("r0", "r1") if mine else WHITE_START)
        for key, value in start.items():
            line = template[key] if key in template else record_lines[key]
            why = f"START: {start_from}'s white-light value, prior unchanged"
            epf[key] = (" ".join([value, *line.split()[1:]]), f"{epf[key][1]}; {why}" if key in epf else why)
    if orbit is not None:
        table = S5_PUBLISHED / "S5_emcee_fitparams_white.csv" if orbit == "record" else own_white_table(run, name)
        values = values_from(table, ORBIT)
        source = "the record's emcee white-light Mean" if orbit == "record" else "this setup's own white-light lsq fit"
        for key in ORBIT:
            epf[key] = (f"{values[key]}    'fixed'    {values[key]}    1    N", f"held at {source}")
    ecf_text = (RECORD / "control_files_Stage5" / f"S5_{LABEL}.ecf").read_text()
    (folder / f"S5_{LABEL}.ecf").write_text(rewrite(ecf_text, ecf, t))
    (folder / f"S5_fit_par_{LABEL}.epf").write_text(rewrite(epf_text, epf, t))
    return folder


def s4_meta(run: pathlib.Path) -> MetaClass:
    """Return the Stage 4 metadata Stage 5 reads, from the record's Stage 4 light-curve file."""
    folder = run / "Stage4" / S4_SUBDIR
    lc_file = folder / f"S4_{LABEL}_ap{SPEC_HW}_bg{BG_HW}_LCData.h5"
    with h5py.File(lc_file) as f:
        low, high = f["wave_low"][()], f["wave_hi"][()]
    if low.size != NCHANNEL:
        raise ValueError(f"{lc_file}: {low.size} channels, expected {NCHANNEL}")
    meta = MetaClass(eventlabel=LABEL)
    meta.topdir = f"{run}/"
    meta.outputdir = f"{folder}/"
    meta.filename_S4_LCData = str(lc_file)
    meta.s4_logname = str(folder / f"S4_{LABEL}.log")
    meta.data_format = "eureka"
    meta.inst = "nirspec"
    meta.photometry = False
    meta.spec_hw, meta.bg_hw = SPEC_HW, BG_HW
    meta.nspecchan, meta.wave_low, meta.wave_hi = NCHANNEL, low, high
    meta.wave = (low + high) / 2
    meta.wave_min, meta.wave_max = float(low[0]), float(high[-1])
    return meta


def main() -> None:
    """Run the fits named on the command line."""
    flags = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    names = flags.get("--setups", ",".join(SETUPS)).split(",")
    orbit = flags.get("--orbit")
    ramp_white = flags.get("--ramp-start") == "white"
    allowed = {"--setups", "--orbit", "--ramp-start"}
    if len(args) not in (1, 4) or not set(names) <= SETUPS.keys() or flags.keys() - allowed:
        raise SystemExit(__doc__)
    if orbit not in (None, "record") or (orbit and len(args) == 1):
        raise SystemExit(f"--orbit={orbit}: only --orbit=record, and only with K N STRIDE")
    if "--ramp-start" in flags and not (ramp_white and len(args) == 4 and all(SETUPS[x].ramp for x in names)):
        raise SystemExit("--ramp-start: only --ramp-start=white, with K N STRIDE and ramp setups")
    run = pathlib.Path(args[0])
    run.mkdir(parents=True, exist_ok=True)
    if not (run / "Stage4").exists():
        (run / "Stage4").symlink_to(PUBLISHED)
    mine: list[int] = []
    tag = "white"
    if len(args) == 4:
        k, n, stride = (int(a) for a in args[1:])
        if not 0 <= k < n or stride < 1:
            raise SystemExit(f"K N STRIDE = {k} {n} {stride}: need 0 <= K < N and STRIDE >= 1")
        mine = list(range(0, NCHANNEL, stride))[k::n]
        tag = f"s{stride}_n{n}_k{k:02d}" + ("_orbitrecord" if orbit else "") + ("_rampwhite" if ramp_white else "")
        if not mine:
            raise SystemExit(f"chunk {k} of {n} at stride {stride} holds no channel")
    batman.transitmodel.TransitModel._get_fac = get_fac_or_finest
    for name in names:
        if (run / name / tag).exists():
            raise FileExistsError(f"{run / name / tag} exists; remove it to fit again")
        say(f"== {name} {tag}: channels {mine or 'none (white-light curve)'}")
        folder = write_files(run, name, tag, mine, (orbit or "own") if mine else None, ramp_white)
        fitlc(LABEL, ecf_path=f"{folder}/", s4_meta=s4_meta(run))
        rps = ", ".join(f"{r:.4g}" for r in FAC_FALLBACKS[:10])
        say(f"{name} {tag}: batman step-size fallback to fac {FINEST_FAC}: {len(FAC_FALLBACKS)} times (rp {rps})")
        FAC_FALLBACKS.clear()
        for table in (run / name / tag).glob("S5_*/ap*_bg*/S5_*_Table_Save_ch*.txt"):  # 3.2 MB each; gzip keeps 1/3
            with table.open("rb") as src, gzip.open(f"{table}.gz", "wb") as dst:
                shutil.copyfileobj(src, dst)
            table.unlink()


if __name__ == "__main__":
    main()
