"""List or download the science uncal files of one JWST observation from MAST, then verify sizes.

usage: query_mast.py PROGRAM OBS OUTDIR {list,download} DETECTORS [SEGMENTS]
  DETECTORS e.g. nrs1+nrs2, mirimage; SEGMENTS e.g. 4 or 12+13, all of them when not given
The observation and the detector names in the file names select the files, whatever the instrument.
A file whose size differs from the MAST product size is accepted only when it is at most one FITS block off and is
structurally whole: its last HDU is the ASDF extension and ends exactly at the end of the file (MAST's listed size can
be one block short of the served file; uncal files carry no FITS checksums to verify instead).
Files are fetched into OUTDIR/partial and moved to OUTDIR once accepted; one that is not is deleted there. A file
already in OUTDIR is never fetched again, changed or deleted: if it is not acceptable, that is an error.
Without SEGMENTS the files must be every segment of one exposure on each detector, by their headers.
A download that writes nothing for STALL_LIMIT_S ends with exit code 3, so the caller's retry can run.
"""

import os
import re
import shutil
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astropy.io import fits
from astroquery.mast import Observations, ObservationsClass

Observations.TIMEOUT = 120  # s, per MAST request
MIN_SCIENCE_BYTES = 10**8  # science uncal files are about 1 GB, TA files under 1 MB
N_PARALLEL = 12  # files at once: one MAST connection gives about 0.7 MB/s; WASP-80b MIRI (7 files) ran at 5.5 MB/s
STALL_LIMIT_S = 600  # MAST sends data without pause: no new byte for this long is a hung connection
STALL_POLL_S = 30
FITS_BLOCK_BYTES = 2880  # FITS files grow in whole blocks of this size


def exit_on_stall(folder: str | Path, limit_s: float, poll_s: float) -> None:
    """End the process once the files in `folder` have not grown for `limit_s` seconds."""
    size, since = -1, time.monotonic()
    while True:
        time.sleep(poll_s)
        now = sum(e.stat().st_size for e in os.scandir(folder) if e.is_file())
        if now != size:
            size, since = now, time.monotonic()
        elif time.monotonic() - since > limit_s:
            print(
                f"STALLED: nothing written to {folder} for {limit_s} s, at {size} bytes. Run it again: finished "
                "files are kept.",
                flush=True,
            )
            os._exit(3)


def fits_complete(path: str) -> bool:
    """Return True when the file's last HDU is the ASDF extension and ends exactly at the end of the file."""
    with fits.open(path, memmap=True) as hdul:
        hdul.readall()
        info = hdul[-1].fileinfo()
        end = info["datLoc"] + info["datSpan"]
        name = hdul[-1].name
    return name == "ASDF" and end == Path(path).stat().st_size


def acceptable(path: Path, listed: int) -> bool:
    """Return whether a file on disk has the listed size, or is whole and within one FITS block of it."""
    size = path.stat().st_size
    if size == listed:
        return True
    whole = abs(size - listed) <= FITS_BLOCK_BYTES and fits_complete(str(path))
    if whole:
        print(f"SIZE_DIFFERS_FILE_COMPLETE {path.name}: {size} bytes on disk, MAST says {listed}", flush=True)
    return whole


def in_segments(name: str, segments: list[int]) -> bool:
    """Return whether a file name is of one of the exposure segments; an empty list takes every segment."""
    return not segments or int(re.search(r"-seg(\d+)_", name).group(1)) in segments


def check_whole_exposure(paths: list[Path]) -> None:
    """Refuse files that are not, on each detector, every segment of one exposure (EXSEGTOT in their headers)."""
    exposures: dict[str, list[tuple[str, int]]] = {}
    for path in paths:
        exposure, rest = path.name.split("-seg")
        exposures.setdefault(rest.split("_")[1], []).append((exposure, fits.getval(path, "EXSEGTOT")))
    for det, found in exposures.items():
        if set(found) != {(found[0][0], len(found))}:
            raise SystemExit(
                f"{det}: the {len(found)} files (exposure, segments in it) {sorted(set(found))} are not every segment "
                f"of one exposure; look at what MAST lists for the observation (files under {MIN_SCIENCE_BYTES} bytes "
                "are left out)"
            )


def main() -> None:
    """List or download the observation's files and verify them (see the module docstring)."""
    prog, obs, outdir, action, dets = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5].split("+")
    segments = [int(k) for k in sys.argv[6].split("+")] if len(sys.argv) > 6 else []
    if action not in ("list", "download"):
        raise SystemExit(f"unknown action {action!r}: use list or download")
    tag = f"jw0{prog}{obs:03d}"
    t = Observations.query_criteria(obs_collection="JWST", proposal_id=prog, dataRights="PUBLIC")
    t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
    prods = Observations.get_product_list(t)
    keep = [
        str(f).startswith(tag) and any(str(f).endswith(f"_{d}_uncal.fits") for d in dets)
        for f in prods["productFilename"]
    ]
    sel = prods[keep]
    sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]  # drops the small target-acquisition files
    _, first = np.unique(sel["productFilename"], return_index=True)
    sel = sel[sorted(first)]
    if len(sel) == 0:
        raise SystemExit(f"no science uncal files for program {prog} obs {obs} detectors {dets}")
    sel = sel[[in_segments(str(f), segments) for f in sel["productFilename"]]]
    if segments and len(sel) != len(segments) * len(dets):
        raise SystemExit(f"segments {segments} of {dets}: expected one file each, found {list(sel['productFilename'])}")
    for r in sel:
        print(r["productFilename"], r["size"])
    print("total bytes", sum(int(s) for s in sel["size"]), flush=True)
    if action == "download":
        listed = {str(r["productFilename"]): int(r["size"]) for r in sel}
        there = [name for name in listed if (Path(outdir) / name).exists()]
        bad = [name for name in there if not acceptable(Path(outdir) / name, listed[name])]
        if bad:
            raise SystemExit(
                f"{outdir} already holds {bad}, not whole or not of the size MAST lists; look at them first"
            )
        missing = [i for i, r in enumerate(sel) if str(r["productFilename"]) not in there]
        partial = Path(outdir) / "partial"
        partial.mkdir(parents=True, exist_ok=True)
        threading.Thread(target=exit_on_stall, args=(partial, STALL_LIMIT_S, STALL_POLL_S), daemon=True).start()

        def fetch(i: int) -> None:
            client = ObservationsClass()  # one client, and so one HTTP session, per thread
            client.TIMEOUT = Observations.TIMEOUT
            client.download_products(sel[i : i + 1], download_dir=str(partial), flat=True, cache=True)

        with ThreadPoolExecutor(N_PARALLEL) as pool:
            list(pool.map(fetch, missing))  # list() re-raises the first download error
        wrong = []
        for name in (str(sel[i]["productFilename"]) for i in missing):
            path = partial / name
            if path.exists() and acceptable(path, listed[name]):
                path.replace(Path(outdir) / name)
                continue
            size = path.stat().st_size if path.exists() else -1
            wrong.append(f"{name}: {size} bytes on disk, MAST says {listed[name]}")
            path.unlink(missing_ok=True)
        if wrong:
            raise SystemExit("incomplete download: " + "; ".join(wrong))
        shutil.rmtree(partial)
        if not segments:
            check_whole_exposure([Path(outdir) / name for name in listed])
        print("DOWNLOAD_VERIFIED", len(sel), "files", flush=True)


if __name__ == "__main__":
    main()
