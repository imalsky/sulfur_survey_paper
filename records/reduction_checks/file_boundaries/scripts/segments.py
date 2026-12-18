"""Integrations per raw file of each finished visit, from the group-level background progress bars of its Stage 1 log.

usage: segments.py PLANET DET    (prints the file sizes and their sum, and the Stage 3 integration count)
"""

import pathlib
import re
import sys

import h5py

ROOT = pathlib.Path(__file__).resolve().parents[4] / "data" / "inhouse_reductions"


def sizes(planet: str, det: str) -> list[int]:
    """Return the number of integrations of each raw file, in the order Stage 1 read them."""
    text = (ROOT / planet / "logs" / f"{det}_stage1.log").read_text(errors="replace")
    text = text.split("Starting Stage 1 Processing")[-1]  # the log holds every run; the last one made the products
    blocks = re.split(r"Starting file \d+ of \d+", text)[1:]
    out = []
    for block in blocks:
        counts = re.findall(r"\b0/(\d+) \[", block)
        if not counts:
            raise SystemExit(f"{planet} {det}: no progress bar in a file block")
        values = {int(c) for c in counts}
        if len(values) != 1:
            raise SystemExit(f"{planet} {det}: progress bars disagree within a file: {sorted(values)}")
        out.append(values.pop())
    return out


def stage3_nint(planet: str, det: str) -> int:
    """Return the number of integrations in the newest Stage 3 SpecData of the visit."""
    files = sorted((ROOT / planet / det / "Stage3").glob("S3_*/ap*/*SpecData.h5"))
    with h5py.File(files[-1], "r") as f:
        return int(f["time"].shape[0])


if __name__ == "__main__":
    s = sizes(sys.argv[1], sys.argv[2])
    print(sys.argv[1], sys.argv[2], s, sum(s), stage3_nint(sys.argv[1], sys.argv[2]))
