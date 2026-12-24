"""White-light fit of each detector of one transit visit, through Eureka! Stage 5.

usage: white_fit.py TARGET

Each detector is fitted alone, as the BOWIE-ALIGN reductions do. Free: mid-transit time, a/R*, inclination, Rp/R*,
a linear baseline and an error multiplier, plus an exponential ramp (amplitude and rate) on a visit whose paper fits
one (targets.toml `ramp`, with its source; never chosen from our data), and on MIRI a Matern-3/2 noise process and
linear terms in the trace's position and width (`noise_gp`, `trace_terms`). Fixed: the period, a circular orbit and the
quadratic limb darkening of the Stage 4 white-light ExoTiC-LD values. A target with `fixed_orbit` (a visit that holds
only part of the transit) holds a/R*, inclination and mid-transit at its targets.toml values in white light too.
The fit is Eureka!'s own white-light fit (its 'white_fixed' parameters) on the Stage 4 science light curves, with
every spectroscopic channel skipped. Each mirror tilt event listed in targets.toml is fitted as a flux step at its
integration and removed (Alderson et al. 2023). Two screens stop the target on an unlisted step: the Stage 3 trace
width before the fit and the white-light residuals after it. Writes TARGET/orbit.json, to which
planet_orbit.py adds the planet's shared orbit, for Stage 5 and compare.py.
"""

import glob
import json
import os
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd
from astropy.table import Table
from reduce import (
    CHAIN_GATED,
    DRIVER,
    MIN_CHAIN_OVER_TAU,
    ONE_THREAD,
    RAMP_RATE_MAX,
    RAMP_RATE_MIN,
    RAMP_RATE_START,
    WHITE_BASELINE_KEYS,
    chain_over_tau,
    detectors,
    lc_file,
    load_settings,
    low_error_integrations,
    newest_dir,
    render_s5,
    topdir_of,
)

DAY_PER_HOUR = 1.0 / 24.0
BJD_MINUS_BMJD = 2400000.5
SEED = 1234
PRIOR_EDGE_FRAC = 0.01  # a fitted value within this fraction of the prior width from a bound is refused
SCREEN_WINDOW = 15  # integrations in each running median of the two screens
SOSS_NO_WIDTH = {"skipped": "SOSS: exoTEDRF Stage 3 writes no trace width"}  # the orbit.json entry
# Trace-width step above which a visit stops, in the units of step_sigma. The WASP-39b 1366/3 tilt event gives
# 11.6 on NRS1 but only 3.5 on NRS2; the largest value on the eight G395 visits with no reported event is 5.7
# (WASP-166b NRS1; each visit's orbit.json "tilt_screen"). The width alone therefore does not show that a visit has
# no event.
WIDTH_SIGMA = 8.0
# White-light residual step above which a visit stops for inspection. The WASP-39b event gives 36.8 (NRS1) and 22.7
# (NRS2) when its step is left out of the model, and 4.2 and 5.1 once it is fitted; the healthy G395 visits read 3.2
# to 5.3. At 7 the screen stops most 800 ppm steps; over 3,200 step-free surrogates of the 16 G395 light curves 2
# read above 7 (records/reduction_checks/screens/). The papers find events by looking at these same series and fit
# a step only where they name one, so a stop here is a look, never an automatic step (extensive_methods.md).
RESIDUAL_SIGMA = 7.0
WHITE_TAGS = {False: "white", True: "white_ramp"}  # Stage 5 folder tag of a fit without and with the ramp


def step_sigma(series: np.ndarray) -> np.ndarray:
    """Return the significance of a step in a time series at each integration (nan where the window does not fit).

    With W = SCREEN_WINDOW and M_k the median of the k-th block of W integrations from i (M_-1 ends at i):
    step(i) = 1.5 (M_0 - M_-1) - 0.5 (M_1 - M_-2), so a jump at i keeps its full size and a linear trend
    cancels. Significance = |step| / (sigma_pt sqrt(5 / W)), sigma_pt the robust point-to-point scatter. The
    noise term is that of means, so the value is about 1.25 times the true sigma; the two limits are empirical.
    """
    w = SCREEN_WINDOW
    if not np.isfinite(series).all():
        raise ValueError(
            f"{int(np.logical_not(np.isfinite(series)).sum())} values of the screened series are not "
            f"finite; check Stage 3 and the white-light fit"
        )
    out = np.full(series.size, np.nan)
    sigma_pt = 1.4826 * np.median(np.abs(np.diff(series) - np.median(np.diff(series)))) / np.sqrt(2.0)
    if not sigma_pt > 0:  # a flat series would give nan or inf, and a nan passes every limit
        raise ValueError("the screened series has no point-to-point scatter; check Stage 3 and the white-light fit")
    for i in range(2 * w, series.size - 2 * w + 1):
        mm2, mm1, m0, m1 = (np.median(series[i + k * w : i + (k + 1) * w]) for k in (-2, -1, 0, 1))
        out[i] = abs(1.5 * (m0 - mm1) - 0.5 * (m1 - mm2)) / (sigma_pt * np.sqrt(5.0 / w))
    return out


def tilt_screen(topdir, det: str, events: list, revision: int) -> dict:
    """Return the largest trace-width step of one detector away from the listed tilt events; raise on a new one."""
    spec = glob.glob(str(topdir / newest_dir(topdir, det, "Stage3", revision) / "*" / "S3_*_SpecData.h5"))
    if len(spec) != 1:
        raise FileNotFoundError(f"expected one Stage 3 SpecData file for {det}, found {spec}")
    with h5py.File(spec[0], "r") as f:
        sigma = step_sigma(np.asarray(f["centroid_sy"][:], dtype=np.float64))
    listed = [
        float(
            np.nanmax(
                sigma[
                    max(e["first_integration"] - SCREEN_WINDOW, 0) : e["first_integration"]
                    + e["n_removed"]
                    + SCREEN_WINDOW
                ]
            )
        )
        for e in events
    ]
    for e in events:  # a listed event raises the statistic wherever a block of the window holds it
        sigma[
            max(e["first_integration"] - 2 * SCREEN_WINDOW, 0) : e["first_integration"]
            + e["n_removed"]
            + 2 * SCREEN_WINDOW
        ] = np.nan
    i = int(np.nanargmax(sigma))
    if sigma[i] > WIDTH_SIGMA:
        raise ValueError(
            f"{det}: the trace width steps by {sigma[i]:.1f} sigma at integration {i} (limit "
            f"{WIDTH_SIGMA}), and targets.toml lists no tilt event there. Look at the trace width "
            f"and the guide-star data; if it is a tilt event, add it to tilt_events with its source"
        )
    return {"largest_unlisted_sigma": float(sigma[i]), "integration": i, "listed_event_sigma": listed}


def residual_screen(run_dir: str, det: str, time_offset: float, cleared: list) -> dict:
    """Return the largest step left in one detector's white-light residuals; raise if the model does not explain it.

    time_offset is the BMJD that Eureka! subtracted from the table's time axis. Masked points are left out.
    cleared lists steps already inspected and kept, as the compared paper did (targets.toml screen_cleared): a
    step within SCREEN_WINDOW integrations of a listed time and no larger than its max_sigma passes, and the
    statistic it raises (2 SCREEN_WINDOW either side, as in tilt_screen) is set aside before the next largest
    step is screened.
    """
    found = glob.glob(os.path.join(run_dir, "S5_*_Table_Save_white.txt"))
    if len(found) != 1:
        raise FileNotFoundError(f"expected one white-light table for {det}, found {found}")
    table = Table.read(found[0], format="ascii.ecsv")
    resid = np.ma.filled(np.ma.asarray(table["lcdata"] - table["model"], dtype=np.float64), np.nan)
    kept = np.flatnonzero(np.isfinite(resid))
    sigma = step_sigma(resid[kept])
    t_kept = np.asarray(table["time"], dtype=np.float64)[kept] + time_offset
    cadence = float(np.median(np.diff(np.asarray(table["time"], dtype=np.float64))))
    i_all = int(np.nanargmax(sigma))
    unlisted = sigma.copy()
    cleared_sigma = []
    for c in cleared:
        near = np.abs(t_kept - c["bmjd"]) <= SCREEN_WINDOW * cadence
        if near.any() and np.nanmax(sigma[near], initial=0.0) <= c["max_sigma"]:
            cleared_sigma.append(float(np.nanmax(sigma[near], initial=0.0)))
            unlisted[np.abs(t_kept - c["bmjd"]) <= 2 * SCREEN_WINDOW * cadence] = np.nan
    i = int(np.nanargmax(unlisted))
    if unlisted[i] > RESIDUAL_SIGMA:
        raise ValueError(
            f"{det}: the white-light residuals step by {unlisted[i]:.1f} sigma at BMJD {t_kept[i]:.5f} "
            f"(limit {RESIDUAL_SIGMA}). Look at the light curve there; if it is a tilt event, add it "
            f"to tilt_events in targets.toml with its source"
        )
    return {
        "largest_sigma": float(sigma[i_all]),
        "t_bmjd": float(t_kept[i_all]),
        "largest_unlisted_sigma": float(unlisted[i]),
        "masked_points": int(resid.size - kept.size),
        "cleared": bool(sigma[i_all] > RESIDUAL_SIGMA),
        "cleared_sigma": cleared_sigma,
    }


def white_start(s: dict, topdir) -> tuple[dict, list]:
    """Return the start values and uniform prior bounds of one detector's white-light fit, and its tilt-step sizes."""
    with h5py.File(lc_file(topdir, s["detector"], "sci"), "r") as f:
        t = np.asarray(f["time"][:], dtype=np.float64)
        flux = np.asarray(f["flux_white"][:], dtype=np.float64)
    tmin, tmax = float(t.min()), float(t.max())
    time_offset = float(np.floor(tmin))
    t14 = s["t14_h"] * DAY_PER_HOUR
    if "t0_start_bjd" in s:  # a measured mid-transit time, for a planet with large timing variations
        t0_start = s["t0_start_bjd"] - BJD_MINUS_BMJD
    else:
        t0_cat = s["t0_bjd"] - BJD_MINUS_BMJD
        t0_start = t0_cat + round((0.5 * (tmin + tmax) - t0_cat) / s["period"]) * s["period"]
    if s["fixed_orbit"]:
        if not (tmin < t0_start - 0.5 * t14 < tmax or tmin < t0_start + 0.5 * t14 < tmax):
            raise ValueError(
                f"{s['target']}: neither contact of the fixed transit at {t0_start:.4f} BMJD (duration "
                f"{s['t14_h']} h) is inside the data span {tmin:.4f}-{tmax:.4f}; check the ephemeris"
            )
    elif not tmin + 0.5 * t14 < t0_start < tmax - 0.5 * t14:
        raise ValueError(
            f"{s['target']}: start mid-transit {t0_start:.4f} BMJD is not inside the data span "
            f"{tmin:.4f}-{tmax:.4f} with half a transit duration to spare; check the ephemeris; a "
            f"visit that holds only part of the transit needs fixed_orbit in targets.toml"
        )
    w = SCREEN_WINDOW
    for e in s["tilt_events"]:  # each step's start size needs a full window of flux on both sides
        if e["first_integration"] < w or e["first_integration"] + e["n_removed"] + w > flux.size:
            raise ValueError(
                f"tilt event at integration {e['first_integration']} is within {w} integrations of an "
                f"end of the {flux.size}-integration light curve; check tilt_events in targets.toml"
            )
    sizes = [
        float(
            np.nanmedian(flux[e["first_integration"] + e["n_removed"] : e["first_integration"] + e["n_removed"] + w])
            / np.nanmedian(flux[e["first_integration"] - w : e["first_integration"]])
            - 1.0
        )
        for e in s["tilt_events"]
    ]
    if s["fixed_orbit"]:  # the bounds are not read by Eureka! for a fixed parameter
        # Eureka! 1.4 fits the white light curve only when a parameter is 'white_free' or 'white_fixed'
        # (s5_fit.py, meta.whitep); with the orbit fixed, Rp/R* is that parameter. In the white fit it is free.
        return {
            "orbit_ptype": "'fixed'",
            "time_offset": time_offset,
            "t0_rel": t0_start - time_offset,
            "t0_lo": 0,
            "t0_hi": 10,
            "inc_value": s["inc"],
            "inc_lo": 0,
            "inc_hi": 90,
            "a_value": s["a_rs"],
            "a_lo": 1,
            "a_hi": 100,
            "rp_start": s["rp_rs"],
            "rp_ptype": "'white_free'",
        }, sizes
    fit = {
        "orbit_ptype": "'white_fixed'",
        "time_offset": time_offset,
        "t0_rel": t0_start - time_offset,
        # Mid-transit prior: the data span less a quarter transit duration at each end.
        "t0_lo": tmin - time_offset + 0.25 * t14,
        "t0_hi": tmax - time_offset - 0.25 * t14,
        "inc_value": min(s["inc"], s["inc_hi"] - 1e-3),
        "inc_lo": s["inc_lo"],
        "inc_hi": s["inc_hi"],
        "a_value": s["a_rs"],
        "a_lo": s["a_lo_frac"] * s["a_rs"],
        "a_hi": s["a_hi_frac"] * s["a_rs"],
        "rp_start": s["rp_rs"],
        "rp_ptype": "'free'",
    }
    return fit, sizes


def read_white(s: dict, topdir, fit: dict, tag: str) -> tuple[dict, str]:
    """Return one detector's white-light result and its folder, unchecked (check_white checks it)."""
    det = s["detector"]
    run = glob.glob(str(topdir / det / f"Stage5_{tag}" / "S5_*" / "*" / "S5_emcee_fitparams_white.csv"))
    if len(run) != 1:
        raise FileNotFoundError(f"expected one white-light result for {det}, found {run}")
    table = pd.read_csv(run[0]).set_index("Parameter")
    est = {
        name: {
            "median": float(r["50th"]),
            "err_lo": float(r["50th"] - r["16th"]),
            "err_hi": float(r["84th"] - r["50th"]),
        }
        for name, r in table.iterrows()
    }
    if s["fixed_orbit"]:  # a/R*, inclination and mid-transit are not fitted: Eureka! lists free parameters only
        rp, a, t0, inc = est["rp"]["median"], fit["a_value"], fit["t0_rel"], fit["inc_value"]
    else:
        rp, a, t0, inc = (est[k]["median"] for k in ("rp", "a", "t0", "inc"))
    chain = chain_over_tau(
        run[0].replace("fitparams_white.csv", "samples_white.h5"),
        s["nwalkers"],
        s["nsteps"] - s["nburn"],
        CHAIN_GATED["white_fixed_orbit" if s["fixed_orbit"] else "white"],
    )
    return {
        "time_offset": fit["time_offset"],
        "t0_bmjd": t0 + fit["time_offset"],
        "t0_bjd_tdb": t0 + fit["time_offset"] + BJD_MINUS_BMJD,
        "a_rs": a,
        "inc": inc,
        "rp": rp,
        "scatter_mult": est["scatter_mult"]["median"],
        "steps": [est[f"step{i}"]["median"] for i in range(len(s["tilt_events"]))],
        **chain._asdict(),
        "estimates": est,
        "priors": "fixed: targets.toml fixed_orbit"
        if s["fixed_orbit"]
        else {
            "t0_bmjd": [fit["t0_lo"] + fit["time_offset"], fit["t0_hi"] + fit["time_offset"]],
            "a_rs": [fit["a_lo"], fit["a_hi"]],
            "inc": [fit["inc_lo"], fit["inc_hi"]],
        },
    }, os.path.dirname(run[0])


def check_white(s: dict, fit: dict, out: dict) -> None:
    """Refuse a white-light fit with a wrong radius, a/R*, mid-transit or ramp rate at a bound, or a short chain.

    The chain floor reads the Rp/R* and free orbit chains only (reduce.py CHAIN_GATED).
    """
    det = s["detector"]
    if abs(out["rp"] / s["rp_rs"] - 1.0) > s["rp_check_frac"]:
        raise ValueError(
            f"{s['target']} {det}: white-light Rp/R* {out['rp']:.4f} is not within "
            f"{s['rp_check_frac']:.0%} of the catalogue {s['rp_rs']:.4f}: wrong planet or a failed fit"
        )
    bounded = (
        []
        if s["fixed_orbit"]
        else [
            ("a/R*", out["a_rs"], fit["a_lo"], fit["a_hi"]),
            ("mid-transit time", out["t0_bmjd"] - fit["time_offset"], fit["t0_lo"], fit["t0_hi"]),
        ]
    )
    if s["ramp"]:  # with fixed_orbit too: the ramp is fitted either way
        bounded.append(("ramp rate r1", out["estimates"]["r1"]["median"], RAMP_RATE_MIN, RAMP_RATE_MAX))
    for name, value, lo, hi in bounded:
        if not np.isfinite(value) or min(value - lo, hi - value) < PRIOR_EDGE_FRAC * (hi - lo):
            raise ValueError(f"{s['target']} {det}: {name} {value:.5f} sits at its prior bound [{lo:.5f}, {hi:.5f}]")
    if out["chain_over_tau"] < MIN_CHAIN_OVER_TAU:
        raise ValueError(
            f"{s['target']} {det}: the white-light chain is {out['chain_over_tau']:.0f} autocorrelation "
            f"times of {out['slowest_gated']} long, below {MIN_CHAIN_OVER_TAU:.0f}; raise white_nsteps in "
            f"targets.toml"
        )


def white_result(s: dict, topdir, fit: dict) -> dict:
    """Return one detector's white-light result, checked and screened for steps, with its ramp setting."""
    out, run_dir = read_white(s, topdir, fit, WHITE_TAGS[s["ramp"]])
    check_white(s, fit, out)
    out["residual_step"] = residual_screen(run_dir, s["detector"], fit["time_offset"], s["screen_cleared"])
    out["baseline"] = {"ramp": s["ramp"], "source": s["ramp_source"]} | {k: s[k] for k in WHITE_BASELINE_KEYS}
    if s["ramp"]:
        out["baseline"].update(r0=out["estimates"]["r0"]["median"], r1=out["estimates"]["r1"]["median"])
    return out


def main() -> None:
    """Fit every detector of the target given as the first command-line argument and write orbit.json."""
    target = sys.argv[1]
    topdir = topdir_of(target)
    dets = detectors(target)
    settings = {d: load_settings(target, d) for d in dets}
    for s in settings.values():
        s["nsteps"] = s["white_nsteps"] or s["nsteps"]
    old = [
        str(topdir / d / f"Stage5_{tag}")
        for d in dets
        for tag in WHITE_TAGS.values()
        if (topdir / d / f"Stage5_{tag}").exists()
    ]
    if old:
        raise FileExistsError(f"earlier white-light output {old} would mix with this run's; move it aside first")
    # SOSS: exoTEDRF's Stage 3 gives no trace-width series, so only the residual screen runs (extensive_methods.md
    # "Reduction settings and their sources", NIRISS SOSS)
    screen = {
        d: SOSS_NO_WIDTH
        if settings[d]["mode"] == "SOSS"
        else tilt_screen(topdir, d, settings[d]["tilt_events"], settings[d]["stage3_revision"])
        for d in dets
    }
    (topdir / "logs").mkdir(exist_ok=True)
    cpus = sorted(os.sched_getaffinity(0))
    # an earlier orbit must not stand beside this run's output if this run fails
    (topdir / "orbit.json").unlink(missing_ok=True)
    fits, ecf_dirs, procs = {}, {}, {}
    for d in dets:  # every start check before any fit is launched, so a refusal leaves no fit running
        s = settings[d]
        fits[d], sizes = white_start(s, topdir)
        nch = len(np.atleast_2d(np.loadtxt(topdir / d / "bins_sci.txt")))
        ramp = {"r1": RAMP_RATE_START} if s["ramp"] else None
        ecf_dirs[d] = render_s5(
            s, topdir, "sci", WHITE_TAGS[s["ramp"]], list(range(nch)), dict(fits[d], ramp=ramp), sizes
        )
    for k, d in enumerate(dets):
        s, ecf_dir, tag = settings[d], ecf_dirs[d], WHITE_TAGS[settings[d]["ramp"]]
        with open(topdir / "logs" / f"{tag}_{d}.log", "w") as log:
            cmd = [
                "taskset",
                "-c",
                str(cpus[k % len(cpus)]),
                sys.executable,
                "-I",
                str(DRIVER / "reduce.py"),
                "s5chunk",
                str(ecf_dir),
                s["label"],
                str(SEED),
            ]
            procs[d] = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, **ONE_THREAD))
    failed = [d for d, p in procs.items() if p.wait() != 0]
    if failed:
        raise RuntimeError(f"white-light fit of {failed} failed; see {topdir / 'logs'}")
    s0 = settings[dets[0]]
    out = {
        "target": target,
        "detectors": {d: white_result(settings[d], topdir, fits[d]) for d in dets},
        "tilt_events": s0["tilt_events"],
        "tilt_screen": screen,
        "low_error_integrations": {d: low_error_integrations(topdir, d) for d in dets},
        "sampler": {d: {k: settings[d][k] for k in ("nwalkers", "nsteps", "nburn")} | {"seed": SEED} for d in dets},
    }
    (topdir / "orbit.json").write_text(json.dumps(out, indent=1))
    print(
        "WHITE_FIT_DONE",
        json.dumps(
            {
                d: {
                    k: v[k]
                    for k in (
                        "t0_bjd_tdb",
                        "a_rs",
                        "inc",
                        "rp",
                        "chain_over_tau",
                        "slowest_ungated",
                        "ungated_chain_over_tau",
                    )
                }
                for d, v in out["detectors"].items()
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
