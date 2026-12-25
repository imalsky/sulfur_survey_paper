"""Mean MIRI LRS slitless ramp per detector row of a public star exposure, streamed from the archive bucket: star_fetch.py NAME KEY [N_INTS]. Same steps as rows_extract.py (linearity, unlit columns, 5 rows either side)."""
import sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
name, key, nmax = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 400
LOCAL = key.startswith("/"); U = "https://stpubdata.s3.amazonaws.com/" + key; sys.argv = ["x", "none", "1"]
src = open("rows_extract.py").read().split("def one(a)")[0].replace("VISIT, NW = sys.argv[1], int(sys.argv[2])", ""); exec(src)
def get(a, b):
    if LOCAL:
        with open(key, 'rb') as fh: fh.seek(a); return fh.read(b - a)
    for _ in range(6):
        try:
            d = urllib.request.urlopen(urllib.request.Request(U, headers={"Range": f"bytes={a}-{b-1}", "User-Agent": "python-urllib"}), timeout=60).read()
            if len(d) == b - a: return d
        except Exception as e: err = e
    raise RuntimeError(err)
b = get(0, 86400); h = fits.Header.fromstring(b); o = len(h.tostring(padding=True)); h2 = fits.Header.fromstring(b[o:]); o += len(h2.tostring(padding=True)); nx, ny, ng, nz = (h2[f"NAXIS{i}"] for i in (1, 2, 3, 4)); fr = nx * ny * ng * 2
print(name, {k: h.get(k) for k in ("TARGNAME", "FILTER", "SUBARRAY", "NGROUPS", "NINTS", "TGROUP", "DATE-OBS", "READPATT")}, nx, ny, ng, nz, flush=True)
i0 = max(nz // 2 - nmax // 2, 0) if nz > nmax else min(3, nz - 1); i1 = min(i0 + nmax, nz)
CH = max(1, 40 // ng)
def part(k):
    q = np.frombuffer(get(o + k * fr, o + min(k + CH, i1) * fr), ">i2").reshape(-1, ng, ny, nx).astype(np.float64) + 32768; return q[:, :, Y0:Y1, X0:X1]
with ThreadPoolExecutor(6) as p: d = np.concatenate(list(p.map(part, range(i0, i1, CH))))
q = np.median(d[:, -2] - d[:, 0], 0); prof = np.median(q[150:250] - np.median(q[150:250], axis=1, keepdims=True), axis=0); cen = 36 - X0 if name.startswith("sky") else int(np.argmax(prof)); x = np.zeros_like(d)
for c in C[::-1]: x = x * d + c
bg = np.abs(np.arange(X1 - X0) - cen) >= 11; x -= np.median(x[..., bg], -1, keepdims=True); ramp = np.median(x[..., cen - 5:cen + 6].sum(-1), 0); pix = np.median(x[..., cen - 10:cen + 11], 0).astype(np.float32); rawp = np.median(d[..., cen - 10:cen + 11], 0).astype(np.float32)
print("   centre column", cen + X0, "ints", len(d), "charge of rows 240-250 at the end", np.round(ramp[-2][-10:].mean()), np.round((ramp[-2] - ramp[0]).max()))
np.savez(f"/scratch/imalsky/unknowns/bfe/pix_{name}.npz", ramp=ramp, ng=ng, core=q[:, cen - 5:cen + 6], pix=pix, raw=rawp, cen=cen + X0, date=h["DATE-OBS"], tgroup=h["TGROUP"])
