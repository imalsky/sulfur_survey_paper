"""WASP-107b's MIRI spectrum less the survey fit's best row, in ppm: ours and the four published ones in our bins.

Run with the workspace python. Reads the rows drawn from the fit (pick_rows.py) and their spectra
(miri_shared_spectra.py). Each spectrum's own mean offset is taken out.
"""

import glob
from pathlib import Path

import numpy as np

PAPER = Path(__file__).resolve().parents[3]
NOW = Path("/scratch/imalsky/unknowns/now")
TABLES = PAPER / "records/published_spectra/raw/WASP-107b"
PUBLISHED = {"Dyrek Eureka!": "5285_1", "Dyrek CASCADe": "5285_2", "Dyrek TEATRO": "5285_3", "Welbanks": "5453_1"}


def read_table(path):
    """Read wavelength (um), depth and error of a NASA Exoplanet Archive table."""
    lines = path.read_text().splitlines()
    head = next(x for x in lines if x.startswith("|"))
    edge = [i for i, ch in enumerate(head) if ch == "|"]
    names = [x.strip() for x in head.strip("|").split("|")]
    rows = [x for x in lines if x and x[0] not in "|\\"]

    def column(name):
        i = names.index(name)
        return np.array([float(x[edge[i] : edge[i + 1]].strip() or "nan") for x in rows])

    return column("CENTRALWAVELNG"), column("PL_TRANDEP") / 100, column("PL_TRANDEPERR1") / 100


o = np.load(NOW / "wasp107b_all_nautilus/observations.npz")
group = o["group"].astype(str)
mu = np.full((len(np.load(NOW / "wasp107b_rows.npz")["iw"]), len(group)), np.nan)
for f in glob.glob(f"{NOW}/wasp107b_mu_*of3.npz"):
    z = np.load(f)
    mu[z["k"]] = z["mu"]
inverse = np.linalg.inv(np.outer(o["sigma"], o["sigma"]) * o["correlation"])
offsets = np.stack([(group == g).astype(float) for g in list(dict.fromkeys(group))[1:]], 1)
e = o["depth"] - mu
e -= np.linalg.solve(offsets.T @ inverse @ offsets, offsets.T @ inverse @ e.T).T @ offsets.T
best = np.argmin(np.einsum("ij,jk,ik->i", e, inverse, e))

miri = group == "MIRI"
low, middle, model = o["wl_lo"][miri], o["wl"][miri], mu[best][miri]
spectra = {"ours": (o["depth"][miri], o["sigma"][miri])}
for name, number in PUBLISHED.items():
    wl, depth, error = read_table(TABLES / f"WASP_107_b_3.12045_{number}.tbl")
    binned = np.full((2, len(low)), np.nan)
    for i, (a, b) in enumerate(zip(low, 2 * middle - low)):
        k = (wl >= a) & (wl < b) & np.isfinite(depth)
        if k.any():
            w = 1 / error[k] ** 2
            binned[:, i] = (depth[k] * w).sum() / w.sum(), w.sum() ** -0.5
    spectra[name] = tuple(binned)

print(f"{'um':14s}", *(f"{x:6.2f}" for x in middle))
for name, (depth, error) in spectra.items():
    k = np.isfinite(depth)
    d = depth - model
    d -= (d[k] / error[k] ** 2).sum() / (1 / error[k] ** 2).sum()
    print(f"{name:14s}", *(f"{1e6 * x:6.0f}" for x in d))
    print(f"{'  error':14s}", *(f"{1e6 * x:6.0f}" for x in error))
