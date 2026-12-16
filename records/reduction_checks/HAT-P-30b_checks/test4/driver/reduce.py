"""Render Eureka! control files for one target and detector from targets.toml, then run Stages 1-5.

usage: reduce.py TARGET DETECTOR [--stages 1 2 3 4 5] [--render-only]

Each stage reads the newest output folder of the stage before it, so a stage can be rerun alone.
Templates are in templates/ ($name placeholders). Every setting comes from targets.toml; a missing
key is an error.
"""

import argparse
import glob
import json
import os
import string
import subprocess
import sys
import threading
import time
import tomllib
from pathlib import Path

import numpy as np
from astropy.io import fits

DRIVER = Path(__file__).resolve().parent
TEMPLATES = DRIVER / "templates"
DAYS_PER_BJD_MJD_OFFSET = 2400000.5  # BJD - BMJD
STAGE_FUNCS = {
    1: ("eureka.S1_detector_processing.s1_process", "rampfitJWST"),
    2: ("eureka.S2_calibrations.s2_calibrate", "calibrateJWST"),
    3: ("eureka.S3_data_reduction.s3_reduce", "reduce"),
    4: ("eureka.S4_generate_lightcurves.s4_genLC", "genlc"),
    5: ("eureka.S5_lightcurve_fitting.s5_fit", "fitlc"),
}
LD_PREFETCH_TIMEOUT_S = 900
DISK_POLL_S = 20


def load_settings(target: str, detector: str) -> dict:
    """Merge the target table and its detector sub-table into one dict."""
    with open(DRIVER / "targets.toml", "rb") as f:
        table = tomllib.load(f)
    if target not in table:
        raise KeyError(f"target {target!r} not in targets.toml; known: {sorted(table)}")
    t = dict(table[target])
    dets = {k: t.pop(k) for k in list(t) if isinstance(t[k], dict)}
    if detector not in dets:
        raise KeyError(f"detector {detector!r} not in targets.toml for {target}; known: {sorted(dets)}")
    t.update(dets[detector])
    t["target"], t["detector"] = target, detector
    return t


def dir_bytes(path: Path) -> int:
    """Return the total size in bytes of the files under a folder."""
    total = 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total


def observation_window(s: dict, topdir: Path) -> dict:
    """Mid-transit predicted near the data (BMJD_TDB), from the uncal headers; cached as json."""
    cache = topdir / s["detector"] / "obs_window.json"
    if cache.exists():
        return json.loads(cache.read_text())
    files = sorted(glob.glob(str(topdir / s["uncal_dir"] / f"*{s['detector']}_uncal.fits")))
    if not files:
        raise FileNotFoundError(f"no {s['detector']}_uncal.fits in {topdir / s['uncal_dir']}; run stage 1 first")
    start, end = [], []
    for f in files:
        h = fits.getheader(f, 0)
        start.append(h["EXPSTART"])
        end.append(h["EXPEND"])
    mid = 0.5 * (min(start) + max(end))
    t0_bmjd = s["t0_bjd"] - DAYS_PER_BJD_MJD_OFFSET
    epoch = round((mid - t0_bmjd) / s["period"])
    t0_pred = t0_bmjd + epoch * s["period"]
    out = {"obs_mid_mjd": mid, "epoch": epoch, "t0_pred_bmjd": t0_pred, "time_offset": float(int(t0_pred))}
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out, indent=1))
    return out


def write_bins(s: dict, topdir: Path) -> tuple[str, float, float]:
    """Convert (wave_mid, full width) columns to lower/upper edges for Eureka! `wave_input`."""
    mid, width = np.loadtxt(s["bins_file"], usecols=(0, 1), unpack=True)
    lo, hi = mid - 0.5 * width, mid + 0.5 * width
    if np.any(lo[1:] < hi[:-1] - 1e-6):
        raise ValueError(f"bins in {s['bins_file']} overlap")
    path = topdir / s["detector"] / "bins.txt"
    np.savetxt(path, np.column_stack([lo, hi]), fmt="%.6f")
    return str(path), float(lo.min()), float(hi.max())


def newest_dir(topdir: Path, detector: str, stage: int) -> str:
    """Return the newest output folder of a stage, relative to topdir, with a trailing slash."""
    runs = sorted(glob.glob(str(topdir / detector / f"Stage{stage}" / f"S{stage}_*")), key=os.path.getmtime)
    if not runs:
        raise FileNotFoundError(f"no Stage {stage} output under {topdir / detector}; run stage {stage} first")
    return os.path.relpath(runs[-1], topdir) + "/"


def render(s: dict, stage: int, topdir: Path, ecf_dir: Path) -> None:
    """Fill the Eureka! control file (and the Stage 5 fit-parameter file) of one stage from the settings."""
    det = s["detector"]
    values = dict(s, topdir=str(topdir) + "/", ncpu=s["ncpu"], outputdir=f"{det}/Stage{stage}/")
    values["inputdir"] = s["uncal_dir"] + "/" if stage == 1 else newest_dir(topdir, det, stage - 1)
    values["xwindow"] = str(s["xwindow"])
    values["ywindow"] = str(s["ywindow"])
    values["ignore_low"] = "None" if s["ignore_low"] < 0 else str(s["ignore_low"])
    if stage == 1:
        observation_window(s, topdir)  # cache before the uncal files are deleted
    if stage >= 4:
        values["wave_input"], values["white_wave_min"], values["white_wave_max"] = write_bins(s, topdir)
    if stage == 5:
        w = observation_window(s, topdir)
        t0 = w["t0_pred_bmjd"] - w["time_offset"]
        values.update(
            time_offset=w["time_offset"],
            t0_offset=t0,
            t0_lo=t0 - s["t0_halfwidth_d"],
            t0_hi=t0 + s["t0_halfwidth_d"],
            fit_par="./S5_fit_par.epf",
        )
        epf = string.Template((TEMPLATES / "S5.epf").read_text()).substitute(values)
        (ecf_dir / "S5_fit_par.epf").write_text(epf)
    text = string.Template((TEMPLATES / f"S{stage}.ecf").read_text()).substitute(values)
    (ecf_dir / f"S{stage}_{s['label']}.ecf").write_text(text)


def run_stage(s: dict, stage: int, topdir: Path, ecf_dir: Path, log_path: Path) -> None:
    """Run one Eureka! stage and append its wall time and peak disk use to the stage log."""
    import importlib

    if stage == 4:
        subprocess.run(
            [
                sys.executable,
                "-I",
                str(DRIVER / "prefetch_ld.py"),
                s["exotic_ld_direc"],
                "stagger",
                str(s["feh"]),
                str(s["teff"]),
                str(s["logg"]),
                f"JWST_NIRSpec_{s['grating']}",
            ],
            check=True,
            timeout=LD_PREFETCH_TIMEOUT_S,
        )
    peak = [dir_bytes(topdir)]
    stop = threading.Event()

    def poll():
        while not stop.wait(DISK_POLL_S):
            peak[0] = max(peak[0], dir_bytes(topdir))

    thread = threading.Thread(target=poll, daemon=True)
    thread.start()
    t0 = time.time()
    modname, func = STAGE_FUNCS[stage]
    getattr(importlib.import_module(modname), func)(s["label"], ecf_path=str(ecf_dir) + "/")
    stop.set()
    thread.join()
    peak[0] = max(peak[0], dir_bytes(topdir))
    rec = {
        "target": s["target"],
        "detector": s["detector"],
        "stage": stage,
        "wall_s": round(time.time() - t0, 1),
        "peak_topdir_bytes": peak[0],
        "end_topdir_bytes": dir_bytes(topdir),
    }
    with open(log_path, "a") as f:
        f.write(json.dumps(rec) + "\n")
    print("STAGE_DONE", rec, flush=True)


def main() -> None:
    """Render and run the stages given on the command line for one target and detector."""
    ap = argparse.ArgumentParser()
    ap.add_argument("target")
    ap.add_argument("detector")
    ap.add_argument("--stages", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    ap.add_argument("--render-only", action="store_true")
    args = ap.parse_args()
    s = load_settings(args.target, args.detector)
    s["label"] = f"{args.target.lower().replace('-', '')}_{args.detector}"
    topdir = DRIVER.parent / args.target
    ecf_dir = topdir / "ecf" / args.detector
    ecf_dir.mkdir(parents=True, exist_ok=True)
    for stage in args.stages:
        render(s, stage, topdir, ecf_dir)
        if not args.render_only:
            run_stage(s, stage, topdir, ecf_dir, topdir / "stage_log.jsonl")


if __name__ == "__main__":
    main()
