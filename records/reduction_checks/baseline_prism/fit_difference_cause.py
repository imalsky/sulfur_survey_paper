"""Find why two least-squares fits of the same light curves differ: limb darkening, or where the minimiser stops.

usage: fit_difference_cause.py OUR_LCDATA PUBLISHED_LCDATA RUN_DIR

Prints the largest difference of each limb-darkening table held by the two Stage 4 files, then the correlation of
the per-channel depth difference (ours minus the record's, least squares) with the difference of each baseline term.
"""

import csv
import pathlib
import sys

import h5py
import numpy as np

PPM = 1e6


def limb_darkening(path: str) -> dict[str, np.ndarray]:
    """Return every limb-darkening table of one Stage 4 file."""
    with h5py.File(path, "r") as f:
        return {k: np.asarray(f[k][()], float) for k in f if k.startswith("exotic-ld")}


def table(path: pathlib.Path) -> dict[str, float]:
    """Return one least-squares fit table as {parameter: value}."""
    with path.open() as f:
        return {row["Parameter"]: float(row["Mean"]) for row in csv.DictReader(f)}


def main() -> None:
    """Print the two checks."""
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    ours, theirs = limb_darkening(sys.argv[1]), limb_darkening(sys.argv[2])
    for key in sorted(set(ours) & set(theirs)):
        diff = np.abs(ours[key] - theirs[key])
        print(f"{key} {ours[key].shape}: largest difference {np.nanmax(diff):.2e}, median {np.nanmedian(diff):.2e}")
    run = pathlib.Path(sys.argv[3])
    published = next((run / "published_Stage5").glob("S5_*/ap6_bg9"))
    rows = []
    for mine in sorted((run / "Stage5_here").glob("lsq_chunk*/S5_*/ap6_bg9/S5_lsq_fitparams_ch*.csv")):
        a, b = table(mine), table(published / f"S5_emcee_lsq_fitparams_{mine.stem.rsplit('_', 1)[1]}.csv")
        rows.append([(a["rp"] ** 2 - b["rp"] ** 2) * PPM, *(a[c] - b[c] for c in ("c0", "c1", "c2"))])
    t = np.array(rows)
    print(f"{len(t)} channels")
    for i, name in enumerate(("c0", "c1", "c2"), 1):
        print(
            f"correlation of the depth difference with the {name} difference: {np.corrcoef(t[:, 0], t[:, i])[0, 1]:+.3f}"
        )


if __name__ == "__main__":
    main()
