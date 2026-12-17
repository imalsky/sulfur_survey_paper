"""Print when the CRDS server activated each reference file the replica uses, and the contexts' dates.

usage: CRDS_PATH=... CRDS_SERVER_URL=... python -E -s crds_dates.py FILE [FILE ...] [--contexts NAME ...]

Read-only queries of the CRDS server (crds.client.api.get_file_info); nothing is downloaded. The point: a file
activated after the record's first pass (box spectra dated 2024-09-24) cannot have been used by that pass.
"""

import argparse
import sys

from crds.client import api

FIELDS = ("activation_date", "delivery_date", "useafter_date", "status", "state")


def main() -> None:
    """Print one line per file or context."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("files", nargs="+")
    parser.add_argument("--contexts", nargs="*", default=[])
    args = parser.parse_args()
    for name in [*args.contexts, *args.files]:
        info = api.get_file_info("jwst", name)
        values = ", ".join(f"{k} {info.get(k, 'n/a')}" for k in FIELDS)
        sys.stdout.write(f"{name}: {values}\n")


if __name__ == "__main__":
    main()
