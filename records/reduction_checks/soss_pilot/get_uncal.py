"""List or download the NIRISS SOSS (CLEAR/GR700XD) science uncal files of one JWST observation from MAST.

usage: get_uncal.py PROGRAM OBS OUTDIR {list,download}
Each file is fetched up to four times; a file whose size differs from the MAST product size is refetched.
"""

import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astroquery.mast import Observations, ObservationsClass

Observations.TIMEOUT = 120  # s, per MAST request
MIN_SCIENCE_BYTES = 10**8  # TSO segments are hundreds of MB; TA files are under 1 MB
N_PARALLEL = 4
N_TRIES = 4

prog, obs, outdir, action = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
tag = f"jw0{prog}{obs:03d}"
t = Observations.query_criteria(
    obs_collection="JWST", proposal_id=prog, instrument_name="NIRISS/SOSS", dataRights="PUBLIC"
)
t = t[[str(i).startswith(f"jw0{prog}-o{obs:03d}") for i in t["obs_id"]]]
print("observations:", list(zip(t["obs_id"], t["filters"])))
prods = Observations.get_product_list(t)
keep = [str(f).startswith(tag) and str(f).endswith("_nis_uncal.fits") for f in prods["productFilename"]]
sel = prods[keep]
sel = sel[[int(s) > MIN_SCIENCE_BYTES for s in sel["size"]]]
_, first = np.unique(sel["productFilename"], return_index=True)
sel = sel[sorted(first)]
if len(sel) == 0:
    raise SystemExit(f"no science uncal files for program {prog} obs {obs}")
for r in sel:
    print(r["productFilename"], r["size"])
print("total bytes", sum(int(s) for s in sel["size"]), flush=True)
if action == "download":
    os.makedirs(outdir, exist_ok=True)

    def ok(r) -> bool:
        """Say whether the file is on disk with the size MAST lists."""
        path = os.path.join(outdir, str(r["productFilename"]))
        return os.path.exists(path) and os.path.getsize(path) == int(r["size"])

    def fetch(i: int) -> str:
        """Download file i, up to N_TRIES times, and return a one-line status."""
        r = sel[i]
        for attempt in range(1, N_TRIES + 1):
            if ok(r):
                return f"{r['productFilename']} ok"
            path = os.path.join(outdir, str(r["productFilename"]))
            if os.path.exists(path):
                os.remove(path)
            client = ObservationsClass()
            client.TIMEOUT = Observations.TIMEOUT
            try:
                client.download_products(sel[i : i + 1], download_dir=outdir, flat=True, cache=False)
            except Exception as exc:  # noqa: BLE001 - retried, and reported below
                print(f"attempt {attempt} of {r['productFilename']} failed: {exc}", flush=True)
        return f"{r['productFilename']} ok" if ok(r) else f"{r['productFilename']} FAILED after {N_TRIES} tries"

    with ThreadPoolExecutor(N_PARALLEL) as pool:
        results = list(pool.map(fetch, range(len(sel))))
    print("\n".join(results))
    if any("FAILED" in x for x in results):
        raise SystemExit("incomplete download")
    print("DOWNLOAD_VERIFIED", len(sel), "files", flush=True)
