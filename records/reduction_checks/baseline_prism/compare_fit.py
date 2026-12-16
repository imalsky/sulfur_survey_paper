"""Compare our Stage 5 fits of the record's light curves with the record's own fit tables (Zenodo 17295045).

usage: compare_fit.py RUN_DIR FIT
  RUN_DIR  the run folder of run_baseline.py (holds Stage5_here/ and published_Stage5/)
  FIT      lsq: our least-squares depths against the record's least-squares depths
           short: our emcee medians and errors against the record's emcee tables

Depths are (Rp/R*)^2 in ppm. The record's emcee error of each channel is the scale of every difference.
"""

import csv
import pathlib
import sys

import numpy as np

PPM = 1e6


def read(path: pathlib.Path) -> dict[str, dict[str, float]]:
    """Return one fit table as {parameter: {column: value}}."""
    with path.open() as f:
        rows = list(csv.DictReader(f))
    return {row["Parameter"]: {k: float(v) for k, v in row.items() if k != "Parameter"} for row in rows}


def main() -> None:
    """Print the comparison named on the command line."""
    if len(sys.argv) != 3 or sys.argv[2] not in ("lsq", "short"):
        raise SystemExit(__doc__)
    run, fit = pathlib.Path(sys.argv[1]), sys.argv[2]
    published = next((run / "published_Stage5").glob("S5_*/ap6_bg9"))
    ours_name = "S5_lsq_fitparams" if fit == "lsq" else "S5_emcee_fitparams"
    theirs_name = "S5_emcee_lsq_fitparams" if fit == "lsq" else "S5_emcee_fitparams"
    rows = []
    for mine in sorted((run / "Stage5_here").glob(f"{fit}_chunk*/S5_*/ap6_bg9/{ours_name}_ch*.csv")):
        channel = mine.stem.rsplit("_", 1)[1]
        a, b = read(mine), read(published / f"{theirs_name}_{channel}.csv")
        e = read(published / f"S5_emcee_fitparams_{channel}.csv")["rp"]
        err = 2 * e["50th"] * 0.5 * (e["+1sigma"] - e["-1sigma"]) * PPM  # the record's emcee depth error, ppm
        key = "Mean" if fit == "lsq" else "50th"
        diff = (a["rp"][key] ** 2 - b["rp"][key] ** 2) * PPM
        ratio = (a["rp"]["+1sigma"] - a["rp"]["-1sigma"]) / (e["+1sigma"] - e["-1sigma"]) if fit == "short" else np.nan
        rows.append((int(channel[2:]), diff, err, ratio, *(a[c][key] - b[c][key] for c in ("c0", "c1", "c2"))))
    if not rows:
        raise SystemExit(f"no {ours_name} tables under {run / 'Stage5_here'}")
    t = np.array(rows)
    z = t[:, 1] / t[:, 2]
    print(f"{len(t)} channels, ours minus the record's, {fit}")
    d = t[:, 1]
    print(f"  depth: mean {d.mean():+.2f} ppm, rms {d.std():.2f} ppm, largest {np.abs(d).max():.2f} ppm")
    print(f"  in units of the record's error: median |d| {np.median(np.abs(z)):.3f}, largest {np.abs(z).max():.3f}")
    print(f"  the record's median depth error: {np.median(t[:, 2]):.0f} ppm")
    if fit == "short":
        r = t[:, 3]
        print(f"  error ratio ours / record: median {np.median(r):.3f}, range {r.min():.3f} to {r.max():.3f}")
    for i, name in enumerate(("c0", "c1", "c2")):
        print(f"  {name}: largest difference {np.abs(t[:, 4 + i]).max():.2e}")
    worst = t[np.argsort(-np.abs(z))[:5]]
    listed = ", ".join(f"{int(w[0])} {w[1]:+.1f} {w[1] / w[2]:+.2f}" for w in worst)
    print("  worst channels (channel, ppm, in errors): " + listed)


if __name__ == "__main__":
    main()
