"""Compare our Stage 5 depths of the published WASP-39b MIRI LRS light curves with the record's spectra.

usage: compare_spectrum.py RUN_DIR FIT [--setups=NAME,NAME] [--table]
  RUN_DIR  the run folder of run_fit.py
  FIT      lsq: our least-squares depths; short: our emcee medians
  --setups the setups to compare (default record,ours)
  --table  instead of the per-bin tables, print one summary row per setup against the published Eureka! spectrum,
           raw and with one constant offset removed, and add up the single-step shifts (see `table`)

Depth is (Rp/R*)^2 in ppm. Our depth minus the published one is given per bin in ppm and in units of that
pipeline's own published error, for the record's Eureka!, SPARTA and Tiberius spectra, matched on bin centre.
The 5.0-10.0 um bins (centres below 10 um) and the bins past 10 um are summarised separately.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np

PAPER = pathlib.Path(__file__).resolve().parents[3]
SPECTRA = (
    PAPER / "records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo"
    "/Figure2_Spectra/spectra"
)
PIPELINES = {
    "Eureka!": "Eureka!-wasp-39b-spectrum.h5",
    "SPARTA": "SPARTA-wasp39b-spectrum.h5",
    "Tiberius": "Tiberius-wasp-39b-spectrum.h5",
}
DEFAULT_SETUPS = ("record", "ours")
# What each setup changes from `record` (the SETUPS of run_fit.py, which this mirrors)
CHANGES = {
    "record": "none",
    "step_ld": "LD fixed, quadratic, Stagger",
    "step_orbit": "t0, inc, a from own white fit",
    "step_noramp": "no ramp",
    "step_band": "step_orbit + 5-10 um white",
    "ours": "survey template, line only",
    "ours_ramp": "survey template + ramp",
}
SIGMA_LIMIT = 2.0  # a bin counts as beyond this many published errors
PPM = 1e6
SPLIT_UM = 10.0  # bin centres below this are inside the survey's 5.0-10.0 um range
CENTRE_DECIMALS = 3  # bin centres are matched after rounding to this many decimals, um


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def read_table(path: pathlib.Path) -> dict[str, dict[str, float]]:
    """Return one Eureka! fit table as {parameter: {column: value}}."""
    with path.open() as f:
        return {
            row["Parameter"]: {k: float(v) for k, v in row.items() if k != "Parameter"} for row in csv.DictReader(f)
        }


def published(name: str) -> dict[float, tuple[float, float]]:
    """Return {bin centre, um: (depth, error), ppm} of one published spectrum."""
    with h5py.File(SPECTRA / PIPELINES[name]) as f:
        centre, depth, err = f["wavelength"][()], f["dppm"][()], f["dppm_error"][()]
    return {round(float(c), CENTRE_DECIMALS): (float(d), float(e)) for c, d, e in zip(centre, depth, err, strict=True)}


def ours(run: pathlib.Path, setup: str, fit: str) -> dict[float, float]:
    """Return {bin centre, um: depth, ppm} of one setup from its channel tables."""
    name, column = ("S5_lsq_fitparams", "Mean") if fit == "lsq" else ("S5_emcee_fitparams", "50th")
    with h5py.File(next((run / f"Stage4_{setup}").glob("*_LCData.h5"))) as f:
        centre = f["wave_mid"][()]
    out = {}
    for path in sorted((run / setup).glob(f"{fit}_chunk*/S5_*/ap*_bg*/{name}_ch*.csv")):
        channel = int(path.stem.rsplit("_ch", 1)[1])
        out[round(float(centre[channel]), CENTRE_DECIMALS)] = table_depth(read_table(path), column)
    if not out:
        raise FileNotFoundError(f"no {name}_ch*.csv under {run / setup}")
    return out


def table_depth(table: dict[str, dict[str, float]], column: str) -> float:
    """Return the depth, ppm, of one channel table."""
    return table["rp"][column] ** 2 * PPM


def summary(label: str, diff: np.ndarray, err: np.ndarray) -> str:
    """Return one summary line of differences (ppm) and their errors (ppm)."""
    z = diff / err
    return (
        f"  {label:<14} n {diff.size:2d}  mean {diff.mean():+8.1f} ppm  median {np.median(diff):+8.1f}  "
        f"rms {np.sqrt(np.mean(diff**2)):7.1f}  | in errors: mean {z.mean():+6.2f}  median |z| "
        f"{np.median(np.abs(z)):5.2f}  max |z| {np.abs(z).max():5.2f}"
    )


def white_rp(run: pathlib.Path, setup: str, fit: str) -> float:
    """Return Rp/R* of a setup's white-light fit."""
    name, column = ("S5_lsq_fitparams_white.csv", "Mean") if fit == "lsq" else ("S5_emcee_fitparams_white.csv", "50th")
    return read_table(next((run / setup / f"{fit}_white").glob(f"S5_*/ap*_bg*/{name}")))["rp"][column]


def stats(diff: np.ndarray, err: np.ndarray) -> tuple[float, float, float, float, int]:
    """Return mean, rms about the mean, median |z|, largest |z| and the count beyond SIGMA_LIMIT of diff and err."""
    z = np.abs(diff / err)
    return float(diff.mean()), float(diff.std()), float(np.median(z)), float(z.max()), int((z > SIGMA_LIMIT).sum())


def row_text(values: tuple[float, float, float, float, int]) -> str:
    """Return one group of statistics as a table cell."""
    return f"{values[0]:+8.1f} {values[1]:7.1f} {values[2]:5.2f} {values[3]:5.2f} {values[4]:2d}"


def table(run: pathlib.Path, fit: str, names: tuple[str, ...]) -> None:
    """Print the step tables (raw and offset removed) against the published Eureka! spectrum and the sum of steps."""
    pub = published("Eureka!")
    groups = {}
    for name in names:
        depths = ours(run, name, fit)
        centres = sorted(c for c in depths if c in pub)
        diff = np.array([depths[c] - pub[c][0] for c in centres])
        err = np.array([pub[c][1] for c in centres])
        groups[name] = (diff, err, np.array(centres) < SPLIT_UM)
    head = "mean   rms m|z|  M|z| n>2"
    for title, remove in (("raw", False), ("one constant offset removed (weighted mean over the 5-10 um bins)", True)):
        say(f"\nTable, {fit}, ours minus published Eureka!, {title}")
        say(f"{'setup':<12} {'change':<30} {'white Rp/R*':>11} | 20 bins 5-10 um: {head} | 8 bins past 10 um: {head}")
        for name, (diff, err, inside) in groups.items():
            outside = np.logical_not(inside)
            offset = 0.0
            if remove:
                w = 1.0 / err[inside] ** 2
                offset = float(np.sum(w * diff[inside]) / np.sum(w))
            d = diff - offset
            cells = f"{row_text(stats(d[inside], err[inside]))} | {row_text(stats(d[outside], err[outside]))}"
            note = f"  (offset {offset:+.1f} ppm)" if remove else ""
            say(f"{name:<12} {CHANGES[name]:<30} {white_rp(run, name, fit):11.5f} | {cells}{note}")
    add_up(groups)


def add_up(groups: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]) -> None:
    """Print the single-step mean shifts and how they add up to `ours_ramp` and `ours` (raw, 5-10 and past 10 um)."""
    need = {"record", "step_ld", "step_orbit", "step_band", "step_noramp", "ours", "ours_ramp"}
    if not need <= groups.keys():
        return
    for label, inside in (("5-10 um", True), ("past 10 um", False)):
        mean = {n: float(g[0][g[2] == inside].mean()) for n, g in groups.items()}
        shift = {n: mean[n] - mean["record"] for n in groups}
        band_extra = shift["step_band"] - shift["step_orbit"]
        to_ramp = shift["step_ld"] + shift["step_orbit"] + band_extra
        to_ours = to_ramp + shift["step_noramp"]
        say(
            f"\nAdding up, mean over the {label} bins, ppm: shift = setup mean minus record mean "
            f"({mean['record']:+.1f})"
        )
        say("  single steps: " + ", ".join(f"{n} {shift[n]:+.1f}" for n in ("step_ld", "step_orbit", "step_noramp")))
        say(f"  step_band minus step_orbit (the band alone): {band_extra:+.1f}")
        say(
            f"  ld + orbit + band = {to_ramp:+.1f}  against ours_ramp minus record {shift['ours_ramp']:+.1f}; "
            f"left over {shift['ours_ramp'] - to_ramp:+.1f}"
        )
        say(
            f"  ld + orbit + band + noramp = {to_ours:+.1f}  against ours minus record {shift['ours']:+.1f}; "
            f"left over {shift['ours'] - to_ours:+.1f}"
        )


def main() -> None:
    """Print the per-bin tables and summaries, or with --table the step tables."""
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    listed = next((f[9:] for f in flags if f.startswith("--setups=")), ",".join(DEFAULT_SETUPS))
    names = tuple(listed.split(","))
    if len(args) != 2 or args[1] not in ("lsq", "short") or not set(names) <= CHANGES.keys():
        raise SystemExit(__doc__)
    run, fit = pathlib.Path(args[0]).resolve(), args[1]
    if "--table" in flags:
        table(run, fit, names)
        return
    pubs = {name: published(name) for name in PIPELINES}
    for setup in names:
        depths = ours(run, setup, fit)
        centres = sorted(depths)
        say(f"\n=== setup {setup}, {fit}: {len(centres)} bins; ours minus published, ppm (and in published errors)")
        say(f"{'um':>7} {'ours':>9} " + " ".join(f"{n + ' pub +- err':>24} {'diff':>8} {'z':>6}" for n in PIPELINES))
        for c in centres:
            cells = []
            for name in PIPELINES:
                if c in pubs[name]:
                    d, e = pubs[name][c]
                    cells.append(f"{d:>13.1f} +-{e:7.1f} {depths[c] - d:>+8.1f} {(depths[c] - d) / e:>+6.2f}")
                else:
                    cells.append(f"{'(no bin)':>24} {'':>8} {'':>6}")
            say(f"{c:7.3f} {depths[c]:9.1f} " + " ".join(cells))
        for name in PIPELINES:
            say(f"summary {setup} {fit} against {name}")
            for label, keep in (
                (f"below {SPLIT_UM:.0f} um", lambda c: c < SPLIT_UM),
                (f"past {SPLIT_UM:.0f} um", lambda c: c > SPLIT_UM),
            ):
                bins = [c for c in centres if c in pubs[name] and keep(c)]
                diff = np.array([depths[c] - pubs[name][c][0] for c in bins])
                err = np.array([pubs[name][c][1] for c in bins])
                say(summary(f"{label} ({bins[0]:.3f}-{bins[-1]:.3f})", diff, err))


if __name__ == "__main__":
    main()
