"""Compare the channel depths of the four baselines of run_steps.py with the record's published depths.

usage: compare_steps.py RUN_DIR TAG [ORBIT_TAG] [SETUP=GLOB ...]
  TAG        chunk folders without the chunk number (s12_n1 reads RUN_DIR/<setup>/s12_n1_k*/); SETUP=GLOB overrides it
  ORBIT_TAG  fits of `line` with the record's orbit (<ORBIT_TAG>_k*_orbitrecord/): splits orbit and baseline parts

Depth = (Rp/R*)^2 in ppm; the record's depth is its emcee median, its error the half-width of the 16-84 % range
(as compare_fit.py of the replica). d = ours minus the record's, z = d / the record's error. Per setup, for all fitted
channels and four wavelength ranges: mean d, rms of d about its mean, median |z|, largest |z|; raw and with one
constant (the 1/error^2-weighted mean of d over all fitted channels) removed. The slope of d against wavelength is an
unweighted least-squares line; its error comes from the scatter about that line, not from the record's errors
(every setup fits the same data). `record` is also compared with the replica's least-squares fits of the same
channels (rung0, orbit at the record's emcee white-light means). Run with `python -I`.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np
from astropy.table import Table

PRISM = pathlib.Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/baseline_prism")
PUBLISHED = PRISM / "published/Stage5/S5_2024-04-29_wasp39b_nirspec_prism_run2/ap6_bg9"
S4_DIR = PRISM / "published/S4_2024-02-27_wasp39b_nirspec_prism_run1/ap6_bg9"
LC_FILE = S4_DIR / "S4_wasp39b_nirspec_prism_ap6_bg9_LCData.h5"
REPLICA = PRISM / "rung0/Stage5_here"
SETUPS = ("record", "line", "line_ramp", "quad_ramp")
RANGES = ((2.2, 3.0), (3.0, 3.5), (3.5, 4.5), (4.5, 5.3))  # um; a channel belongs by its centre
PPM = 1e6
# chi-square by which a larger, nested model may exceed a smaller one before it counts as stalled: the minimiser
# works on chi-square plus the Gaussian priors of c0-c2 and r0, which add about (c2 / 0.01)^2 < 1 here
NEST_TOL = 1.0
NESTS = (("line", "record"), ("line", "line_ramp"), ("record", "quad_ramp"), ("line_ramp", "quad_ramp"))


def say(message: str) -> None:
    """Print one line."""
    print(message)  # noqa: T201


def read(path: pathlib.Path) -> dict[str, dict[str, float]]:
    """Return one fit table as {parameter: {column: value}}."""
    with path.open() as f:
        return {r["Parameter"]: {k: float(v) for k, v in r.items() if k != "Parameter"} for r in csv.DictReader(f)}


def chi2(path: pathlib.Path) -> float:
    """Return the chi-square of one fit from its Table_Save file (plain or gzipped), with the fit's own errors."""
    t = Table.read(path, format="ascii.ecsv")
    data, err, model = (np.ma.filled(np.ma.asarray(t[c], dtype=float), np.nan) for c in ("lcdata", "lcerr", "model"))
    keep = np.isfinite(data) & np.isfinite(err) & np.isfinite(model)
    return float(np.sum(((data[keep] - model[keep]) / err[keep]) ** 2))


def ours(folders: list[pathlib.Path], with_chi2: bool) -> dict[int, dict[str, float]]:
    """Return {channel: least-squares values, and "chi2" if asked} from the fit tables under the folders."""
    out = {}
    for folder in folders:
        for table in folder.glob("S5_*/ap6_bg9/S5_lsq_fitparams_ch*.csv"):
            ch = table.stem.rsplit("_ch", 1)[1]
            out[int(ch)] = {k: v["Mean"] for k, v in read(table).items()}
            if with_chi2:
                saved = sorted(table.parent.glob(f"S5_*_Table_Save_ch{ch}.txt*"))
                if len(saved) != 1:
                    raise FileNotFoundError(f"expected one Table_Save file for channel {ch} in {table.parent}")
                out[int(ch)]["chi2"] = chi2(saved[0])
    return out


def stats(d: np.ndarray, z: np.ndarray) -> str:
    """Return n, mean d, rms about the mean, median |z| and largest |z| as one table cell."""
    if d.size == 0:
        return f"{0:3d} {'-':>8} {'-':>7} {'-':>5} {'-':>5}"
    return f"{d.size:3d} {d.mean():+8.1f} {d.std():7.1f} {np.median(np.abs(z)):5.2f} {np.abs(z).max():5.2f}"


def slope(wave: np.ndarray, d: np.ndarray) -> tuple[float, float]:
    """Return the least-squares slope of d against wavelength and its error from the scatter, ppm per um."""
    x = wave - wave.mean()
    b = float(np.sum(x * d) / np.sum(x**2))
    resid = d - d.mean() - b * x
    return b, float(np.sqrt(np.sum(resid**2) / (d.size - 2) / np.sum(x**2)))


def orbit_split(
    run: pathlib.Path,
    orbit_tag: str,
    channels: list[int],
    depth: dict[str, np.ndarray],
    replica: dict[int, dict[str, float]],
    wave: np.ndarray,
    masks: list[np.ndarray],
    heads: list[str],
) -> None:
    """Print each setup's step from the replica split at fits with the record's orbit (<orbit_tag>_k*_orbitrecord)."""
    say("")
    say("orbit held at the record's emcee white-light values: baseline part = held fit minus the replica rung0")
    say("(record's baseline, same orbit); other part = own-orbit fit minus held fit (the orbit; for a ramp setup also")
    say("the different chunks, whose channels start from the previous channel's solution)")
    say(f"{'setup':10} {'part':8} " + " ".join(f"{h:>12}" for h in heads) + "   slope ppm/um")
    rep_depth = np.array([replica[c]["rp"] ** 2 * PPM for c in channels])
    for s in ("line", "quad_ramp"):  # line_ramp's held run used the template start, its own run the white start
        held = ours(sorted((run / s).glob(f"{orbit_tag}_k*_orbitrecord")), with_chi2=False)
        if not held or s not in depth:
            continue
        if set(held) != set(channels):
            raise SystemExit(f"{s} {orbit_tag}: channels {sorted(held)} differ from {channels}")
        d_held = np.array([held[c]["rp"] ** 2 * PPM for c in channels])
        for part, d in (("baseline", d_held - rep_depth), ("other", depth[s] - d_held)):
            b, be = slope(wave, d)
            cells = " ".join(f"{d[m].mean():+12.1f}" for m in masks)
            say(f"{s:10} {part:8} {cells}   {b:+7.1f} +- {be:5.1f}")


def main() -> None:
    """Print the steps table."""
    args = [a for a in sys.argv[1:] if "=" not in a]
    globs = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
    if len(args) not in (2, 3) or globs.keys() - set(SETUPS):
        raise SystemExit(__doc__)
    run, tag = pathlib.Path(args[0]), args[1]
    with h5py.File(LC_FILE) as f:
        wave_all = f["wave_mid"][()].astype(float)
    globs = {s: globs.get(s, f"{tag}_k*") for s in SETUPS}
    fits = {s: ours(sorted((run / s).glob(globs[s])), with_chi2=True) for s in SETUPS}
    if not fits["record"]:
        raise SystemExit(f"no `record` fits under {run}/record/{globs['record']}")
    absent = [s for s in SETUPS if not fits[s]]
    fits = {s: v for s, v in fits.items() if v}
    names = tuple(fits)
    nests = tuple(n for n in NESTS if set(n) <= set(names))
    if absent:
        say(f"no fits of {absent}: left out")
    say("folders: " + ", ".join(f"{s}/{g}" for s, g in globs.items()))
    channels = sorted(fits["record"])
    missing = {s: sorted(set(channels) ^ set(v)) for s, v in fits.items() if set(v) != set(channels)}
    if not channels or missing:
        raise SystemExit(f"setups do not hold the same channels: {missing or 'none fitted'}")
    wave = wave_all[channels]
    pub, err = [], []
    for c in channels:
        e = read(PUBLISHED / f"S5_emcee_fitparams_ch{c:03d}.csv")["rp"]
        pub.append(e["50th"] ** 2 * PPM)
        err.append(2 * e["50th"] * 0.5 * (e["+1sigma"] - e["-1sigma"]) * PPM)
    pub, err = np.array(pub), np.array(err)
    depth = {s: np.array([v[c]["rp"] ** 2 * PPM for c in channels]) for s, v in fits.items()}

    replica = ours(sorted(REPLICA.glob("lsq_chunk*")), with_chi2=False)
    rd = np.array([depth["record"][i] - replica[c]["rp"] ** 2 * PPM for i, c in enumerate(channels)])
    say(f"{len(channels)} channels {channels[0]}..{channels[-1]} ({wave[0]:.3f}-{wave[-1]:.3f} um), chunks {tag}_k*")
    say(f"record minus the replica rung0, same channels: mean {rd.mean():+.2f} ppm, largest |d| {np.abs(rd).max():.2f}")
    say(f"the record's median depth error over these channels: {np.median(err):.0f} ppm")

    masks = [np.ones(wave.size, dtype=bool)] + [(wave >= lo) & (wave < hi) for lo, hi in RANGES]
    heads = ["all"] + [f"{lo}-{hi} um" for lo, hi in RANGES]
    head = " | ".join(f"{h:^31}" for h in heads)
    cols = " | ".join(f"{'n':>3} {'mean':>8} {'rms':>7} {'m|z|':>5} {'M|z|':>5}" for _ in heads)
    for removed in (False, True):
        say("")
        say("ours minus the record's published depth, ppm" + (", one weighted constant removed" if removed else ""))
        say(f"{'setup':10} {'offset':>7} | {head} | slope ppm/um")
        say(f"{'':10} {'':>7} | {cols} |")
        for s in names:
            d = depth[s] - pub
            offset = float(np.sum(d / err**2) / np.sum(1 / err**2)) if removed else 0.0
            d -= offset
            z = d / err
            b, be = slope(wave, d)
            cells = " | ".join(stats(d[m], z[m]) for m in masks)
            say(f"{s:10} {offset:+7.1f} | {cells} | {b:+7.1f} +- {be:5.1f}")
    say("")
    say("each setup minus our `record`, ppm: mean +- standard error (rms / sqrt(n)) per range, and the slope")
    say(f"{'setup':10} " + " ".join(f"{h:>15}" for h in heads) + "   slope ppm/um")
    for s in names[1:]:
        d = depth[s] - depth["record"]
        b, be = slope(wave, d)
        cells = " ".join(f"{d[m].mean():+7.1f} +-{d[m].std(ddof=1) / np.sqrt(m.sum()):5.1f}" for m in masks)
        say(f"{s:10} {cells}   {b:+7.1f} +- {be:5.1f}")
    if len(args) == 3:
        orbit_split(run, args[2], channels, depth, replica, wave, masks, heads)
    say("")
    gain = {(a, b): np.array([fits[a][c]["chi2"] - fits[b][c]["chi2"] for c in channels]) for a, b in nests}
    for (a, b), g in gain.items():
        bad = [c for c, v in zip(channels, g, strict=True) if v < -NEST_TOL]
        say(f"nesting chi2({a}) - chi2({b}): median {np.median(g):+.2f}, smallest {g.min():+.2f}; stalled {bad}")
    say("")
    say("per channel: wavelength um, record's depth and error ppm, ours minus the record's for each setup (ppm),")
    say("then the chi-square drop of each nested pair (larger model last)")
    pairs = " ".join(f"{a[:4]}-{b[:4]:>6}" for a, b in nests)
    say(f"{'ch':>4} {'um':>6} {'depth':>8} {'err':>5} " + " ".join(f"{s:>10}" for s in names) + f"  {pairs}")
    for i, c in enumerate(channels):
        diffs = " ".join(f"{depth[s][i] - pub[i]:+10.1f}" for s in names)
        drops = " ".join(f"{gain[n][i]:+11.2f}" for n in nests)
        say(f"{c:4d} {wave[i]:6.3f} {pub[i]:8.1f} {err[i]:5.0f} {diffs}  {drops}")


if __name__ == "__main__":
    main()
