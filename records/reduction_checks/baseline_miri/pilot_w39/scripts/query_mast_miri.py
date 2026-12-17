"""Download the science uncal files of one JWST MIRI LRS slitless observation from MAST and verify sizes.

usage: query_mast_miri.py PROGRAM OBS OUTDIR {list,download}
Copy of code/reduction_pipeline/query_mast.py, changed only in the instrument and the file suffix.
A download that writes nothing for STALL_LIMIT_S ends with exit code 3, so a rerun can continue.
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
MIN_SCIENCE_BYTES = 10**8  # science uncal files are about 1.5 GB, TA files under 1 MB
N_PARALLEL = 4  # files fetched at once
STALL_LIMIT_S = 600
STALL_POLL_S = 30
INSTRUMENT = "MIRI/SLITLESS"
SUFFIX = "_mirimage_uncal.fits"


def exit_on_stall(folder: str, limit_s: float, poll_s: float) -> None:
    """End the process once the files in `folder` have not grown for `limit_s` seconds."""
    size, since = -1, time.monotonic()
    while True:
        time.sleep(poll_s)
        now = sum(e.stat().st_size for e in os.scandir(folder) if e.is_file())
        if now != size:
            size, since = now, time.monotonic()
        elif time.monotonic() - since > limit_s:
            print(f"STALLED at {size} bytes; run again", flush=True)  # noqa: T201
            os._exit(3)


def main() -> None:
    """List, then optionally download and verify, the visit's uncal files."""
    prog, obs, outdir, action = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    tag = f"jw0{prog}{obs:03d}"
    t = Observations.query_criteria(
        obs_collection="JWST", proposal_id=prog, instrument_name=INSTRUMENT, dataRights="PUBLIC"
    )
    t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
    prods = Observations.get_product_list(t)
    keep = [str(f).startswith(tag) and str(f).endswith(SUFFIX) for f in prods["productFilename"]]
    sel = prods[keep]
    sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]
    _, first = np.unique(sel["productFilename"], return_index=True)
    sel = sel[sorted(first)]
    if len(sel) == 0:
        raise SystemExit(f"no science uncal files for program {prog} obs {obs}")
    for r in sel:
        print(r["productFilename"], r["size"])  # noqa: T201
    print("total bytes", sum(int(s) for s in sel["size"]), flush=True)  # noqa: T201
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
            wrong.append(f"{r['productFilename']}: {size} on disk, MAST {int(r['size'])}")
            if size >= 0:
                path.unlink()
    if wrong:
        raise SystemExit("incomplete download: " + "; ".join(wrong))
    print("DOWNLOAD_VERIFIED", len(sel), "files", flush=True)  # noqa: T201


if __name__ == "__main__":
    main()
