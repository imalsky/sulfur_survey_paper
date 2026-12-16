"""Download the science uncal files of JWST visit jw01281003001 (NIRISS SOSS) from MAST and verify their sizes.

usage: python -E -s download_uncal.py OUTDIR [--list]

Imitates code/reduction_pipeline/query_mast.py (read, not imported) for NIRISS/SOSS: the products of program 1281
observation 3 whose names start with jw01281003001 and end with _nis_uncal.fits, above 1e8 bytes (the science
segments; target acquisition files are small). Each file is fetched by astroquery and its size is compared with the
MAST product size. A file shorter than the MAST size is resumed (astroquery sends a Range request when the file
exists); a longer one is deleted and fetched again; at most four retries per file. The segments download in parallel,
one thread and HTTP session each. A download that writes nothing for STALL_LIMIT_S seconds ends the process with exit
code 3, as query_mast.py does, so the caller's loop runs it again and the partial files resume. Prints
DOWNLOAD_VERIFIED when every file matches.
"""

import argparse
import logging
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from astroquery.mast import Observations, ObservationsClass

PROGRAM = "1281"
OBS_PREFIX = "jw01281-o003"
FILE_PREFIX = "jw01281003001"
SUFFIX = "_nis_uncal.fits"
MIN_SCIENCE_BYTES = 10**8
MAX_RETRIES = 4
Observations.TIMEOUT = 120  # s, per MAST request
STALL_LIMIT_S = 300
STALL_POLL_S = 30

log = logging.getLogger("download_uncal")


def science_products() -> list[tuple[str, int, object]]:
    """Return (file name, MAST size in bytes, product row) of each science uncal segment of the visit."""
    obs = Observations.query_criteria(
        obs_collection="JWST", proposal_id=PROGRAM, instrument_name="NIRISS/SOSS", dataRights="PUBLIC"
    )
    obs = obs[[str(i).startswith(OBS_PREFIX) for i in obs["obs_id"]]]
    if len(obs) == 0:
        raise SystemExit(f"no MAST observation {OBS_PREFIX} for NIRISS/SOSS")
    prods = Observations.get_product_list(obs)
    keep = [str(f).startswith(FILE_PREFIX) and str(f).endswith(SUFFIX) for f in prods["productFilename"]]
    sel = prods[keep]
    sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]
    _, first = np.unique(sel["productFilename"], return_index=True)
    sel = sel[sorted(first)]
    if len(sel) == 0:
        raise SystemExit(f"no science uncal files {FILE_PREFIX}*{SUFFIX} on MAST")
    return [(str(r["productFilename"]), int(r["size"]), sel[i : i + 1]) for i, r in enumerate(sel)]


def fetch(name: str, size: int, row: object, outdir: Path) -> None:
    """Download one product until its size equals the MAST size, with at most MAX_RETRIES retries."""
    client = ObservationsClass()  # one client, and so one HTTP session, per thread
    client.TIMEOUT = Observations.TIMEOUT
    path = outdir / name
    for attempt in range(1 + MAX_RETRIES):
        if path.exists() and path.stat().st_size == size:
            log.info("%s: %d bytes, equal to MAST", name, size)
            return
        if path.exists() and path.stat().st_size > size:
            log.info("%s: %d bytes on disk, more than MAST's %d; deleting", name, path.stat().st_size, size)
            path.unlink()
        log.info("%s: download attempt %d of %d", name, attempt + 1, 1 + MAX_RETRIES)
        try:
            client.download_products(row, download_dir=str(outdir), flat=True, cache=False)
        except Exception:
            log.exception("%s: attempt %d raised", name, attempt + 1)
            time.sleep(30)
    if not (path.exists() and path.stat().st_size == size):
        raise SystemExit(f"{name}: not verified after {1 + MAX_RETRIES} attempts")
    log.info("%s: %d bytes, equal to MAST", name, size)


def exit_on_stall(folder: Path) -> None:
    """End the process with exit code 3 once the files in folder have not grown for STALL_LIMIT_S seconds."""
    size, since = -1, time.monotonic()
    while True:
        time.sleep(STALL_POLL_S)
        now = sum(p.stat().st_size for p in folder.iterdir() if p.is_file())
        if now != size:
            size, since = now, time.monotonic()
        elif time.monotonic() - since > STALL_LIMIT_S:
            log.info(
                "STALLED: nothing written to %s for %d s at %d bytes; partial files are kept",
                folder,
                STALL_LIMIT_S,
                size,
            )
            os._exit(3)


def main() -> None:
    """Parse arguments, list the products, and download and verify them unless --list is given."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--list", action="store_true", help="list products and sizes only")
    args = parser.parse_args()
    logging.basicConfig(stream=sys.stdout, level=logging.INFO, format="%(asctime)s %(message)s")
    prods = science_products()
    for name, size, _ in prods:
        log.info("MAST product %s %d", name, size)
    log.info("total bytes %d", sum(s for _, s, _ in prods))
    if args.list:
        return
    args.outdir.mkdir(parents=True, exist_ok=True)
    threading.Thread(target=exit_on_stall, args=(args.outdir,), daemon=True).start()
    with ThreadPoolExecutor(len(prods)) as pool:  # one MAST connection delivers about 0.7 MB/s (query_mast.py)
        list(pool.map(lambda p: fetch(p[0], p[1], p[2], args.outdir), prods))  # list() re-raises a thread's error
    log.info("DOWNLOAD_VERIFIED %d files", len(prods))


if __name__ == "__main__":
    main()
