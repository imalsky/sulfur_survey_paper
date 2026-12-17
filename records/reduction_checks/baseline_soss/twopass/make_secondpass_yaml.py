"""Write a second-pass yaml: the replica's yaml with the three first-pass inputs pointing at our own first pass.

usage: python -I make_secondpass_yaml.py REPLICA_YAML FIRSTPASS_WORK_DIR PRODUCTS_DIR OUT_YAML

Replaces, and only replaces, the values of soss_timeseries (PRODUCTS_DIR/white_lcurve_order1.npy), outlier_maps
(the three *pixelflags.fits of FIRSTPASS_WORK_DIR's Stage 1) and centroids (its Stage 2 *_centroids.csv). The
replica's yaml is the record's run_DMS.yaml with the path keys set for this machine, so the second pass differs
from the record's standard run only in where these three files come from. Refuses unless every file exists.
"""

import argparse
import re
import sys
from pathlib import Path


def main() -> None:
    """Write OUT_YAML."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("replica_yaml", type=Path)
    parser.add_argument("firstpass", type=Path)
    parser.add_argument("products", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out_dir = args.firstpass.resolve() / "pipeline_outputs_directory"
    flags = sorted((out_dir / "Stage1").glob("*-seg00?_*pixelflags.fits"))
    cents = sorted((out_dir / "Stage2").glob("*_centroids.csv"))
    lc = args.products.resolve() / "white_lcurve_order1.npy"
    if len(flags) != 3 or len(cents) != 1 or not lc.exists():
        raise SystemExit(f"first-pass products incomplete: flags {flags}, centroids {cents}, light curve {lc}")
    text = args.replica_yaml.read_text()
    body = text[text.index("# ========================= BEGIN DMS CONFIG FILE") :]
    subs = [
        (r"soss_timeseries : '[^']*'", f"soss_timeseries : '{lc}'"),
        (r"outlier_maps : \[\n(  '[^']*',?\n){3}\]", "outlier_maps : [\n" + ",\n".join(f"  '{f}'" for f in flags)
         + "\n]"),
        (r'centroids : "[^"]*"', f'centroids : "{cents[0]}"'),
    ]  # fmt: skip
    for pattern, new in subs:
        body, n = re.subn(pattern, lambda _m, new=new: new, body)
        if n != 1:
            raise SystemExit(f"pattern {pattern!r} matched {n} times in {args.replica_yaml}")
    head = (f"# {args.out.name}: second pass of the HAT-P-12b record (Zenodo 19356398) fed with our own first pass.\n"
            f"# The replica's yaml ({args.replica_yaml.name}) with only these three values changed:\n"
            f"#   soss_timeseries -> {lc}\n#   outlier_maps    -> the three pixel-flag files of {out_dir / 'Stage1'}\n"
            f"#   centroids       -> {cents[0]}\n")  # fmt: skip
    args.out.write_text(head + body)
    sys.stdout.write(f"wrote {args.out}\n")


if __name__ == "__main__":
    main()
