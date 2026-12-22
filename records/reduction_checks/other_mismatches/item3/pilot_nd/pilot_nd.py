"""Run the Eureka!-only NIRISS SOSS pilot for one visit, one step at a time.

usage:
  pilot.py VISIT stage {1,2,3}                      Stages 1-3 (both orders)
  pilot.py VISIT s4 GRID ORDER                      Stage 4 on a published grid
  pilot.py VISIT ld GRID ORDER                      ExoTiC-LD quadratic coefficients on the exact grid edges
  pilot.py VISIT white ORDER                        white-light fit of one order (on the primary grid's range)
  pilot.py VISIT s5 GRID ORDER NSTEPS NBURN [VARIANT]  channel fits, orbit fixed to the white fit, 4 processes
  pilot.py s5chunk ECF_DIR LABEL SEED               one Stage 5 process (called by s5 and white)

Eureka! 1.4 is run as shipped: none of the survey driver's two repairs is applied.
Control files are rendered from templates/ (make_templates.py) into ecf/<visit>/.
"""

import glob
import json
import os
import string
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item3/pilot_nd")
TEMPLATES = HERE / "templates"
DATA = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/other_mismatches/item3/data")
PUB = HERE / "published"
CPUS = [46, 47]
DAY_PER_HOUR = 1.0 / 24.0
BJD_MINUS_BMJD = 2400000.5
NWALKERS = 50
LD_MU_MIN = 0.2  # S4 template minmu
ONE_THREAD = {"OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1"}
WHITE_SEED = 1234

# System and stellar values: survey targets.toml and records/planet_parameters/reduction_params.csv (NASA
# Exoplanet Archive pscomppars). Orbit priors as the survey driver (targets.toml defaults).
VISITS = {
    "w39b": dict(
        program="1366",
        obs=1,
        period=4.0552941,
        t0_bjd=2455342.96913,
        t14_h=2.8032,
        a_rs=11.39,
        inc=87.32,
        rp_rs=0.1457,
        teff=5485,
        logg=4.453,
        feh=0.01,
        primary="cm24",
    ),
    "w96b": dict(
        program="2734",
        obs=2,
        period=3.4252602,
        t0_bjd=2456258.0621,
        t14_h=2.4264,
        a_rs=9.255,
        inc=85.6,
        rp_rs=0.11986,
        teff=5540,
        logg=4.42,
        feh=0.14,
        primary="r26",
    ),
}
A_LO_FRAC, A_HI_FRAC, INC_LO, INC_HI = 0.6, 1.4, 75.0, 90.0
STAGE_FUNCS = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
}


def newest(topdir: Path, folder: str) -> str:
    """Return the newest Eureka! output folder under topdir/folder, relative to topdir, with a trailing slash."""
    runs = sorted(glob.glob(str(topdir / folder / "S*_*")), key=os.path.getmtime)
    if not runs:
        raise FileNotFoundError(f"no output under {topdir / folder}")
    return os.path.relpath(runs[-1], topdir) + "/"


def render(name: str, values: dict, out: Path) -> None:
    """Fill the $name fields of a template with the given values and write the result to out."""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(string.Template((TEMPLATES / name).read_text()).substitute(values))


def grid_file(visit: str, grid: str, order: int) -> Path:
    """Return the path of the bin-edge file of a published grid."""
    return PUB / f"{visit}_{grid}_o{order}_bins.txt"


def run_eureka(stage: int, label: str, ecf_dir: Path) -> None:
    """Run one Eureka! stage on the control files in ecf_dir and print its wall time."""
    import importlib

    mod, func = STAGE_FUNCS[stage]
    t0 = time.time()
    getattr(importlib.import_module(mod), func)(label, ecf_path=str(ecf_dir) + "/")
    print(f"STAGE{stage}_DONE {label} wall_s={time.time() - t0:.0f}", flush=True)


def stage(visit: str, n: int) -> None:
    """Render the control file of Stage n for a visit and run it."""
    topdir = DATA / visit
    inputdir = "uncal/" if n == 1 else newest(topdir, f"Stage{n - 1}")
    ecf_dir = HERE / "ecf" / visit / f"s{n}"
    render(
        f"S{n}.ecf",
        dict(topdir=str(topdir) + "/", inputdir=inputdir, outputdir=f"Stage{n}/"),
        ecf_dir / f"S{n}_{visit}.ecf",
    )
    run_eureka(n, visit, ecf_dir)


def s4(visit: str, grid: str, order: int) -> None:
    """Render the Stage 4 control file for one grid and order, and run it."""
    v, topdir = VISITS[visit], DATA / visit
    edges = np.loadtxt(grid_file(visit, grid, order))
    ecf_dir = HERE / "ecf" / visit / f"s4_{grid}_o{order}"
    render(
        "S4.ecf",
        dict(
            topdir=str(topdir) + "/",
            inputdir=newest(topdir, "Stage3"),
            outputdir=f"Stage4_{grid}_o{order}/",
            order=order,
            wave_min=f"{edges[:, 0].min():.6f}",
            wave_max=f"{edges[:, 1].max():.6f}",
            wave_input=str(grid_file(visit, grid, order)),
            feh=v["feh"],
            teff=v["teff"],
            logg=v["logg"],
        ),
        ecf_dir / f"S4_{visit}.ecf",
    )
    run_eureka(4, visit, ecf_dir)


def ld(visit: str, grid: str, order: int) -> None:
    """Quadratic ExoTiC-LD (Stagger) coefficients for every bin and for the white range, on the exact edges."""
    from exotic_ld import StellarLimbDarkening

    v = VISITS[visit]
    edges = np.loadtxt(grid_file(visit, grid, order))
    sld = StellarLimbDarkening(
        M_H=v["feh"],
        Teff=v["teff"],
        logg=v["logg"],
        ld_model="stagger",
        ld_data_path=str(DATA / "exotic_ld_data"),
        verbose=1,
    )
    mode = f"JWST_NIRISS_SOSSo{order}"
    um_to_aa = 1e4
    coeffs = np.array([sld.compute_quadratic_ld_coeffs(e * um_to_aa, mode, mu_min=LD_MU_MIN) for e in edges])
    white = sld.compute_quadratic_ld_coeffs(
        np.array([edges[:, 0].min(), edges[:, 1].max()]) * um_to_aa, mode, mu_min=LD_MU_MIN
    )
    out = DATA / visit / "ld"
    out.mkdir(parents=True, exist_ok=True)
    np.savetxt(out / f"ld_{grid}_o{order}.txt", coeffs, fmt="%.6f")
    np.savetxt(out / f"ld_{grid}_o{order}_white.txt", np.atleast_2d(white), fmt="%.6f")
    print("LD_DONE", grid, order, "white", white, "channels", len(coeffs))


def lc_file(topdir: Path, grid: str, order: int) -> str:
    """Return the path of the one Stage 4 light-curve file of the newest run for a grid and order."""
    found = glob.glob(str(topdir / newest(topdir, f"Stage4_{grid}_o{order}") / "*" / "S4_*_LCData.h5"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one LCData file, found {found}")
    return found[0]


def render_s5(visit: str, grid: str, order: int, tag: str, skip: list, fit: dict, nsteps: int, nburn: int) -> Path:
    """Render the Stage 5 control and fit-parameter files for one process and return their folder."""
    v, topdir = VISITS[visit], DATA / visit
    ecf_dir = HERE / "ecf" / visit / f"s5_{tag}"
    values = dict(
        v,
        **fit,
        topdir=str(topdir) + "/",
        inputdir=newest(topdir, f"Stage4_{grid}_o{order}"),
        outputdir=f"Stage5_{tag}/",
        fit_par="./S5_fit_par.epf",
        nsteps=nsteps,
        nwalkers=NWALKERS,
        nburn=nburn,
        skip_channels=str(skip),
        ld_file=str(topdir / "ld" / f"ld_{grid}_o{order}.txt"),
        ld_file_white=str(topdir / "ld" / f"ld_{grid}_o{order}_white.txt"),
    )
    render("S5.ecf", values, ecf_dir / f"S5_{visit}.ecf")
    render("S5.epf", values, ecf_dir / "S5_fit_par.epf")
    return ecf_dir


def launch(cmds: list, logdir: Path, name: str, first_cpu: int = 0) -> None:
    """Run each command pinned to one CPU of CPUS, write its log, and raise if any command fails."""
    logdir.mkdir(parents=True, exist_ok=True)
    procs = []
    for k, cmd in enumerate(cmds):
        log = open(logdir / f"{name}_{k:02d}.log", "w")
        cpu = CPUS[(first_cpu + k) % len(CPUS)]
        procs.append(
            subprocess.Popen(
                ["taskset", "-c", str(cpu)] + cmd,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=dict(os.environ, **ONE_THREAD),
            )
        )
    failed = [k for k, p in enumerate(procs) if p.wait() != 0]
    if failed:
        raise RuntimeError(f"{name}: processes {failed} failed; see {logdir}")


def white(visit: str, order: int) -> None:
    """Fit the white light curve of one order with the orbit free and write its orbit_o<order>.json."""
    import h5py

    v, topdir = VISITS[visit], DATA / visit
    grid = v["primary"]
    with h5py.File(lc_file(topdir, grid, order), "r") as f:
        t = np.asarray(f["time"][:], dtype=np.float64)
    tmin, tmax = float(t.min()), float(t.max())
    off = float(np.floor(tmin))
    t14 = v["t14_h"] * DAY_PER_HOUR
    t0_cat = v["t0_bjd"] - BJD_MINUS_BMJD
    t0 = t0_cat + round((0.5 * (tmin + tmax) - t0_cat) / v["period"]) * v["period"]
    if not tmin + 0.5 * t14 < t0 < tmax - 0.5 * t14:
        raise ValueError(f"start mid-transit {t0:.4f} not inside the data {tmin:.4f}-{tmax:.4f}")
    fit = dict(
        orbit_ptype="'white_fixed'",
        time_offset=off,
        t0_rel=t0 - off,
        t0_lo=tmin - off + 0.25 * t14,
        t0_hi=tmax - off - 0.25 * t14,
        inc_value=min(v["inc"], INC_HI - 1e-3),
        inc_lo=INC_LO,
        inc_hi=INC_HI,
        a_value=v["a_rs"],
        a_lo=A_LO_FRAC * v["a_rs"],
        a_hi=A_HI_FRAC * v["a_rs"],
        rp_start=v["rp_rs"],
    )
    nch = len(np.loadtxt(grid_file(visit, grid, order)))
    ecf_dir = render_s5(visit, grid, order, f"white_o{order}", list(range(nch)), fit, 3000, 1000)
    launch(
        [[sys.executable, "-E", "-s", str(HERE / "pilot.py"), "s5chunk", str(ecf_dir), visit, str(WHITE_SEED)]],
        topdir / "logs",
        f"white_o{order}",
        first_cpu=order - 1,
    )
    import pandas as pd

    res = glob.glob(str(topdir / f"Stage5_white_o{order}" / "S5_*" / "*" / "S5_emcee_fitparams_white.csv"))
    if len(res) != 1:
        raise FileNotFoundError(f"expected one white result, found {res}")
    tab = pd.read_csv(res[0]).set_index("Parameter")
    est = {
        k: {"median": float(r["50th"]), "lo": float(r["50th"] - r["16th"]), "hi": float(r["84th"] - r["50th"])}
        for k, r in tab.iterrows()
    }
    out = dict(
        order=order,
        grid=grid,
        time_offset=off,
        t0_bmjd=est["t0"]["median"] + off,
        a_rs=est["a"]["median"],
        inc=est["inc"]["median"],
        rp=est["rp"]["median"],
        scatter_mult=est["scatter_mult"]["median"],
        estimates=est,
        priors=fit,
        fitparams=res[0],
    )
    (topdir / f"orbit_o{order}.json").write_text(json.dumps(out, indent=1))
    print("WHITE_DONE", json.dumps({k: out[k] for k in ("t0_bmjd", "a_rs", "inc", "rp", "scatter_mult")}))


def s5(visit: str, grid: str, order: int, nsteps: int, nburn: int, variant: str = "") -> None:
    """Fit every channel of a grid with the orbit fixed to the white fit, split over CPUS processes."""
    topdir = DATA / visit
    o = json.loads((topdir / f"orbit_o{order}.json").read_text())
    fit = dict(
        orbit_ptype="'fixed'",
        time_offset=o["time_offset"],
        t0_rel=o["t0_bmjd"] - o["time_offset"],
        t0_lo=0,
        t0_hi=10,
        inc_value=o["inc"],
        inc_lo=0,
        inc_hi=90,
        a_value=o["a_rs"],
        a_lo=1,
        a_hi=100,
        rp_start=o["rp"],
    )
    nch = len(np.loadtxt(grid_file(visit, grid, order)))
    chans = list(range(nch))
    tag = f"{grid}_o{order}{variant}"
    if (topdir / f"Stage5_{tag}").exists():
        raise FileExistsError(f"{topdir / f'Stage5_{tag}'} exists; move it aside first")
    cmds = []
    for k in range(min(len(CPUS), len(chans))):
        mine = chans[k :: len(CPUS)]
        skip = [c for c in range(nch) if c not in mine]
        ecf_dir = render_s5(visit, grid, order, f"{tag}/chunk{k:02d}", skip, fit, nsteps, nburn)
        cmds.append([sys.executable, "-E", "-s", str(HERE / "pilot.py"), "s5chunk", str(ecf_dir), visit, str(1000 + k)])
    t0 = time.time()
    launch(cmds, topdir / "logs", f"s5_{tag}")
    print(f"S5_DONE {tag} channels={len(chans)} wall_s={time.time() - t0:.0f}")


def s5chunk(ecf_dir: str, label: str, seed: str) -> None:
    """Run one Stage 5 process with a fixed random seed."""
    np.random.seed(int(seed))  # Eureka! draws its walker start positions from numpy's global generator
    from eureka.S5_lightcurve_fitting.s5_fit import fitlc

    fitlc(label, ecf_path=ecf_dir + "/")


def main() -> None:
    """Dispatch the command line to the step named by its arguments."""
    a = sys.argv[1:]
    if a[0] == "s5chunk":
        s5chunk(*a[1:4])
    elif a[1] == "stage":
        stage(a[0], int(a[2]))
    elif a[1] == "s4":
        s4(a[0], a[2], int(a[3]))
    elif a[1] == "ld":
        ld(a[0], a[2], int(a[3]))
    elif a[1] == "white":
        white(a[0], int(a[2]))
    elif a[1] == "s5":
        s5(a[0], a[2], int(a[3]), int(a[4]), int(a[5]), a[6] if len(a) > 6 else "")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
