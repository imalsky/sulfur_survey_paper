"""Stream the raw short-wave readings of HD 209458b's F444W visit; keep the star's columns (1700-1890) of every reading, by segment."""
import sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
sys.argv = ["x", "none", "0", "0"]
OUT = "/scratch/imalsky/unknowns/sw209/"
U = "https://stpubdata.s3.amazonaws.com/jwst/public/jw01274/jw01274003001/jw01274003001_04103_00001-seg%03d_nrca1_uncal.fits"
def get(url, a, b):
    err = None
    for _ in range(6):
        try:
            d = urllib.request.urlopen(urllib.request.Request(url, headers={"Range": f"bytes={a}-{b - 1}", "User-Agent": "python-urllib"}), timeout=120).read()
            if len(d) == b - a: return d
        except Exception as e: err = e
    raise RuntimeError(f"{url} {a}: {err}")
for seg in range(1, 11):
    u = U % seg; b = get(u, 0, 60480); h = fits.Header.fromstring(b); o = len(h.tostring(padding=True)); h2 = fits.Header.fromstring(b[o:]); o += len(h2.tostring(padding=True))
    nx, ny, ng, nz = (h2[f"NAXIS{i}"] for i in (1, 2, 3, 4)); assert h2["EXTNAME"] == "SCI" and h2["BITPIX"] == 16 and h2["BZERO"] == 32768
    fr = nx * ny * ng * 2
    def part(k): return (np.frombuffer(get(u, o + k * fr, o + min(k + 12, nz) * fr), ">i2").reshape(-1, ng, ny, nx)[..., 1700:1890].astype("i4") + 32768).astype("u2")
    with ThreadPoolExecutor(10) as p: r = np.concatenate(list(p.map(part, range(0, nz, 12))))
    np.save(OUT + f"raw_{seg:02d}.npy", r); print(seg, r.shape, h["INTSTART"], h["INTEND"], flush=True)
