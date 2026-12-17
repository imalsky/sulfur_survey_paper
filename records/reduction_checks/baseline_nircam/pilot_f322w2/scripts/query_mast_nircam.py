"""List or download the science uncal files of one JWST NIRCam grism time-series observation, then verify sizes.

usage: query_mast_nircam.py PROGRAM OBS OUTDIR {list,download} DETECTORS   (DETECTORS e.g. nrcalong)
A copy of code/reduction_pipeline/query_mast.py with the instrument set to NIRCam grism.
A downloaded file whose size differs from the MAST product size is an error (a retry fetches it again).
A download that writes nothing for STALL_LIMIT_S ends with exit code 3.
"""

import os
import pathlib
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astroquery.mast import Observations, ObservationsClass

Observations.TIMEOUT = 120  # s, per MAST request
INSTRUMENT = "NIRCAM/GRISM"
MIN_SCIENCE_BYTES = 10**8  # science uncal files are about 1 GB, TA files under 1 MB
N_PARALLEL = 4  # files fetched at once: one MAST connection delivers about 0.7 MB/s
STALL_LIMIT_S = 600
STALL_POLL_S = 30


def say(text: str) -> None:
    """Print one line and flush."""
    sys.stdout.write(text + "\n")
    sys.stdout.flush()


def exit_on_stall(folder: str, limit_s: float, poll_s: float) -> None:
    """End the process once the files in `folder` have not grown for `limit_s` seconds."""
    size, since = -1, time.monotonic()
    while True:
        time.sleep(poll_s)
        now = sum(e.stat().st_size for e in os.scandir(folder) if e.is_file())
        if now != size:
            size, since = now, time.monotonic()
        elif time.monotonic() - since > limit_s:
            say(f"STALLED: nothing written to {folder} for {limit_s} s, at {size} bytes.")
            os._exit(3)


def main() -> None:
    """Query MAST, print the selected files, and download and verify them if asked."""
    prog, obs, outdir, action = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    dets = sys.argv[5].split("+")
    tag = f"jw0{prog}{obs:03d}"
    t = Observations.query_criteria(
        obs_collection="JWST", proposal_id=prog, instrument_name=INSTRUMENT, dataRights="PUBLIC"
    )
    t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
    prods = Observations.get_product_list(t)
    keep = [
        str(f).startswith(tag) and any(str(f).endswith(f"_{d}_uncal.fits") for d in dets)
        for f in prods["productFilename"]
    ]
    sel = prods[keep]
    sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]
    _, first = np.unique(sel["productFilename"], return_index=True)
    sel = sel[sorted(first)]
    if len(sel) == 0:
        raise SystemExit(f"no science uncal files for program {prog} obs {obs} detectors {dets}")
    for r in sel:
        say(f"{r['productFilename']} {r['size']}")
    say(f"total bytes {sum(int(s) for s in sel['size'])}")
    if action != "download":
        return
    pathlib.Path(outdir).mkdir(parents=True, exist_ok=True)
    threading.Thread(target=exit_on_stall, args=(outdir, STALL_LIMIT_S, STALL_POLL_S), daemon=True).start()

    def fetch(i: int) -> None:
        client = ObservationsClass()
        client.TIMEOUT = Observations.TIMEOUT
        client.download_products(sel[i : i + 1], download_dir=outdir, flat=True, cache=True)

    with ThreadPoolExecutor(N_PARALLEL) as pool:
        list(pool.map(fetch, range(len(sel))))
    wrong = []
    for r in sel:
        path = pathlib.Path(outdir) / str(r["productFilename"])
        size = path.stat().st_size if path.exists() else -1
        if size != int(r["size"]):
            wrong.append(f"{r['productFilename']}: {size} bytes on disk, MAST says {int(r['size'])}")
            if size >= 0:
                path.unlink()
    if wrong:
        raise SystemExit("incomplete download: " + "; ".join(wrong))
    say(f"DOWNLOAD_VERIFIED {len(sel)} files")


if __name__ == "__main__":
    main()
