"""Make the first-pass light-curve products from a first pass's Stage 3 spectra, with the record's notebook rule.

usage: python -I make_firstpass_products.py STAGE3_SPECTRA OUT_DIR

The rule is the record's Reduction/first_run/make_lcurves.ipynb (read, not run), which calls create_lcurves.py:
- white_lcurve_order1.npy: order 1 summed over every column, then divided by its mean over the create_lcurves
  baseline (all integrations but 0 and 95:-52). The notebook's pixel cut [5:-5] is overwritten by its next line,
  which starts again from the uncut spectra, so all columns are summed.
- spectral_lightcurve_order{1,2}.npy: every column of each order divided by its baseline mean.
The light-curve helpers are those of compare_lightcurves.py, which reproduces the record's first-pass files from
the record's first-pass spectra at 0.0 ppm (replica logs, validate_compare_lightcurves.log).
"""

import argparse
import sys
from pathlib import Path

import numpy as np

# The shared comparison scripts are tracked once, in the replica folder beside this one.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "replica"))
from compare_lightcurves import normalise, unpack


def main() -> None:
    """Write the three .npy files."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("spectra", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    spec = unpack(args.spectra)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    products = {"white_lcurve_order1.npy": normalise(np.nansum(spec[1]["flux"], axis=1))}
    products |= {f"spectral_lightcurve_order{o}.npy": normalise(spec[o]["flux"]) for o in (1, 2)}
    for name, arr in products.items():
        np.save(args.out_dir / name, arr)
        sys.stdout.write(f"wrote {args.out_dir / name} shape {arr.shape}\n")


if __name__ == "__main__":
    main()
