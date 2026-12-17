"""Locate the residual between one of our first passes and the record's first pass.

usage: python -I diagnose_firstpass.py {project TARGET BASE OTHER... [--names N,...] | changed TARGET BASE OTHER |
       maskedges CSV_A CSV_B --width W --dimy 256 | vote BASE_FLAGS_DIR OTHER_STAGE1_DIR RECORD_FIRST_RUN}

project: Stage 3 spectra; per order, fits d = TARGET/BASE - 1 by least squares on the columns OTHER_k/BASE - 1, on
points within CLIP robust sigmas in every quantity; reports the coefficients, the share of sum(d^2) explained and
the share in each column's time mean (where a static difference such as a reference file would sit).
changed: on the points where OTHER differs from BASE, the median distance of each from TARGET.
maskedges: columns where the integer trace-mask edges of the 1/f step differ between two centroids files.
vote: on pixels where the replica's flags (OTHER_STAGE1_DIR *gainscalestep.fits, exoTEDRF's rule via
compare_flags.py) and the record's disagree, whether our flags (BASE_FLAGS_DIR *pixelflags.fits) side with either;
all integrations, and away from NEAR integrations of any segment end.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

# The shared comparison scripts are tracked once, in the replica folder beside this one.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "replica"))
from compare_flags import our_flags, record_flags

CLIP = 5.0  # robust sigmas (1.4826 MAD) kept in the projection
MAD_TO_SIGMA = 1.4826
NEAR = 2  # integrations on each side of a segment end left out of the "away" vote
ORDERS = (1, 2)


def flux(path: Path, order: int) -> np.ndarray:
    """Return the (ints, columns) flux of one order of an exoTEDRF box-spectra file."""
    with fits.open(path) as h:
        return np.asarray(h[f"Flux O{order}"].data, dtype=float)


def project(target: Path, base: Path, others: list[Path], names: list[str]) -> None:
    """Print the least-squares projection of TARGET - BASE on each OTHER - BASE, per order."""
    for order in ORDERS:
        f0 = flux(base, order)
        with np.errstate(divide="ignore", invalid="ignore"):
            d = flux(target, order) / f0 - 1
            cols = [flux(o, order) / f0 - 1 for o in others]
        ok = np.isfinite(d) & np.all([np.isfinite(c) for c in cols], axis=0)
        for q in [d, *cols]:
            med = np.median(q[ok])
            sig = MAD_TO_SIGMA * np.median(np.abs(q[ok] - med))
            ok &= np.abs(q - med) < CLIP * sig
        y = d[ok]
        x = np.stack([c[ok] for c in cols], axis=1)
        coef, *_ = np.linalg.lstsq(x, y, rcond=None)
        explained = 1 - np.sum((y - x @ coef) ** 2) / np.sum(y**2)
        dm = np.where(ok, d, np.nan)
        col_mean = np.nanmean(dm, axis=0)
        n_col = ok.sum(axis=0)
        good = n_col > 0
        static = np.sum(n_col[good] * col_mean[good] ** 2) / np.sum(y**2)
        terms = ", ".join(f"{n} {c:+.3f}" for n, c in zip(names, coef, strict=True))
        sys.stdout.write(f"order {order}: {ok.sum()} of {d.size} points kept; rms d {np.sqrt(np.mean(y**2)):.3g}; "
                         f"coefficients {terms}; share of sum(d^2) explained {explained:.3f}; share in the "
                         f"per-column time mean {static:.3f}\n")  # fmt: skip
    sys.stdout.write(f"(CLIP {CLIP} robust sigmas on every quantity)\n")


def changed(target: Path, base: Path, other: Path) -> None:
    """Print, on the points where OTHER differs from BASE, how far each is from TARGET (median fraction)."""
    for order in ORDERS:
        f_t, f_b, f_o = flux(target, order), flux(base, order), flux(other, order)
        sel = np.isfinite(f_t) & np.isfinite(f_b) & np.isfinite(f_o) & (f_o != f_b)
        with np.errstate(divide="ignore", invalid="ignore"):
            d_b = np.abs(f_b[sel] / f_t[sel] - 1)
            d_o = np.abs(f_o[sel] / f_t[sel] - 1)
        n_o, n_b = int((d_o < d_b).sum()), int((d_b < d_o).sum())
        sys.stdout.write(f"order {order}: {sel.sum()} of {f_b.size} points differ between OTHER and BASE; there, "
                         f"median |x / TARGET - 1|: BASE {np.nanmedian(d_b):.3g}, OTHER {np.nanmedian(d_o):.3g}; "
                         f"OTHER closer on {n_o}, BASE closer on {n_b}\n")  # fmt: skip


def read_centroids(path: Path) -> dict[str, np.ndarray]:
    """Return the columns of a TracingStep centroids csv (# lines are comments; an empty field becomes NaN)."""
    with path.open() as f:
        rows = [line.strip().split(",") for line in f if not line.startswith("#")]
    return {k: np.array([float(r[i]) if r[i] else np.nan for r in rows[1:]]) for i, k in enumerate(rows[0])}


def maskedges(csv_a: Path, csv_b: Path, width: float, dimy: int) -> None:
    """Print the columns where the integer trace-mask edges of the scale-achromatic 1/f step differ."""
    a, b = read_centroids(csv_a), read_centroids(csv_b)
    for key in ("ypos o1", "ypos o2", "ypos o3"):
        ok = np.isfinite(a[key]) & np.isfinite(b[key])
        edges = [
            (np.maximum(0, c[key][ok] - width / 2).astype(int), np.minimum(dimy, c[key][ok] + width / 2).astype(int))
            for c in (a, b)
        ]
        low = int((edges[0][0] != edges[1][0]).sum())
        up = int((edges[0][1] != edges[1][1]).sum())
        sys.stdout.write(f"{key}: {ok.sum()} columns finite in both; lower edge differs in {low}, upper in {up}\n")
    rule = f"edges int(max(0, y - w/2)) and int(min({dimy}, y + w/2)), stage1.py 1696-1735"
    sys.stdout.write(f"(width {width}, {rule})\n")


def vote(base_dir: Path, other_stage1: Path, first_run: Path) -> None:
    """Print the three-way vote on pixels where the replica and the record disagree."""
    files = sorted(base_dir.glob("*-seg00?_*pixelflags.fits"))
    base = np.concatenate([np.asarray(fits.getdata(f, 1)) != 0 for f in files])
    other, s_other = our_flags(other_stage1)
    ref, s_ref = record_flags(first_run)
    other, ref = other.astype(bool), ref.astype(bool)
    if not base.shape == other.shape == ref.shape:
        raise SystemExit(f"flag cubes differ: ours {base.shape}, replica {other.shape}, record {ref.shape}")
    near = np.zeros(base.shape[0], dtype=bool)
    for s in [*s_other[1:], *s_ref[1:]]:
        near[max(s - NEAR, 0) : s + NEAR + 1] = True
    for label, sel in (("all integrations", slice(None)), (f"away from segment ends (+-{NEAR})", ~near)):
        b, o, r = base[sel], other[sel], ref[sel]
        dis = o != r
        with_rec = int((dis & (b == r)).sum())
        with_rep = int((dis & (b == o)).sum())
        new = int(((o == r) & (b != r)).sum())
        sys.stdout.write(f"{label}: replica and record disagree on {int(dis.sum())} pixels; our first pass sides with "
                         f"the record on {with_rec}, with the replica on {with_rep}; differs from both where they "
                         f"agree on {new}\n")  # fmt: skip


def main() -> None:
    """Dispatch to project or vote."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("project")
    p.add_argument("target", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("others", type=Path, nargs="+")
    p.add_argument("--names")
    c = sub.add_parser("changed")
    c.add_argument("target", type=Path)
    c.add_argument("base", type=Path)
    c.add_argument("other", type=Path)
    m = sub.add_parser("maskedges")
    m.add_argument("csv_a", type=Path)
    m.add_argument("csv_b", type=Path)
    m.add_argument("--width", type=float, required=True)
    m.add_argument("--dimy", type=int, required=True)
    v = sub.add_parser("vote")
    v.add_argument("base_dir", type=Path)
    v.add_argument("other_stage1", type=Path)
    v.add_argument("first_run", type=Path)
    args = parser.parse_args()
    if args.cmd == "project":
        names = args.names.split(",") if args.names else [o.name for o in args.others]
        if len(names) != len(args.others):
            raise SystemExit(f"--names has {len(names)} entries for {len(args.others)} files")
        project(args.target, args.base, args.others, names)
    elif args.cmd == "changed":
        changed(args.target, args.base, args.other)
    elif args.cmd == "maskedges":
        maskedges(args.csv_a, args.csv_b, args.width, args.dimy)
    else:
        vote(args.base_dir, args.other_stage1, args.first_run)


if __name__ == "__main__":
    main()
