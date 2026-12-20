"""List or download the science uncal files of one JWST observation from MAST, then verify sizes.

usage: query_mast.py PROGRAM OBS OUTDIR {list,download} DETECTORS   (DETECTORS e.g. nrs1+nrs2, mirimage)
The observation and the detector names in the file names select the files, whatever the instrument.
A downloaded file whose size differs from the MAST product size is kept only when it is at most one FITS block
off and is structurally whole: its last HDU is the ASDF extension and ends exactly at the end of the file (MAST's
listed size can be one block short of the served file; uncal files carry no FITS checksums to verify instead).
Otherwise it is an error and the file is deleted.
A download that writes nothing for STALL_LIMIT_S ends with exit code 3, so the caller's retry can run.
"""

import os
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


def exit_on_stall(folder: str, limit_s: float, poll_s: float) -> None:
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


def main() -> None:
    """List or download the observation's files and verify them (see the module docstring)."""
    prog, obs, outdir, action, dets = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5].split("+")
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
    for r in sel:
        print(r["productFilename"], r["size"])
    print("total bytes", sum(int(s) for s in sel["size"]), flush=True)
    if action == "download":
        os.makedirs(outdir, exist_ok=True)
        threading.Thread(target=exit_on_stall, args=(outdir, STALL_LIMIT_S, STALL_POLL_S), daemon=True).start()

        def fetch(i: int) -> None:
            client = ObservationsClass()  # one client, and so one HTTP session, per thread
            client.TIMEOUT = Observations.TIMEOUT
            client.download_products(sel[i : i + 1], download_dir=outdir, flat=True, cache=True)

        with ThreadPoolExecutor(N_PARALLEL) as pool:
            list(pool.map(fetch, range(len(sel))))  # list() re-raises the first download error
        wrong = []
        for r in sel:
            path = os.path.join(outdir, str(r["productFilename"]))
            size = os.path.getsize(path) if os.path.exists(path) else -1
            if size != int(r["size"]):
                if size >= 0 and abs(size - int(r["size"])) <= FITS_BLOCK_BYTES and fits_complete(path):
                    print(
                        f"SIZE_DIFFERS_FILE_COMPLETE {r['productFilename']}: {size} bytes on disk, MAST says "
                        f"{int(r['size'])}",
                        flush=True,
                    )
                    continue
                wrong.append(f"{r['productFilename']}: {size} bytes on disk, MAST says {int(r['size'])}")
                if size >= 0:
                    os.remove(path)
        if wrong:
            raise SystemExit("incomplete download: " + "; ".join(wrong))
        print("DOWNLOAD_VERIFIED", len(sel), "files", flush=True)


if __name__ == "__main__":
    main()
