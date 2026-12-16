"""100 against 1000 bar depth difference by instrument band, with each column's deep temperature and certificates.

Usage (from the vulcan-retrieval root): python scratch/tint_floor/compare.py
"""

from pathlib import Path

import numpy as np

RES = Path("scratch/tint_floor/res")
R_BIN = 100.0
DEEP_SPECIES = ("H2O", "CH4", "CO", "CO2", "NH3", "HCN", "H2S")
X_MIN = 1e-9  # a species is compared where either column has it above this
DEEP_DEX = 0.05  # a larger abundance difference at 1 or 10 bar marks a bottom error
BANDS = {"SOSS 1.0-2.8": (1.0, 2.8), "NIRSpec 2.8-5.2": (2.8, 5.2), "SO2 3.9-4.2": (3.9, 4.2), "MIRI 5-12": (5.0, 12.0)}


def binned(wl, depth):
    """Return the bin centres and the mean transit depth in each log-spaced wavelength bin of resolution R_BIN."""
    edges = np.exp(np.arange(np.log(1.0), np.log(12.0) + 1.0 / R_BIN, 1.0 / R_BIN))
    idx = np.digitize(wl, edges) - 1
    out = np.array([depth[idx == i].mean() if np.any(idx == i) else np.nan for i in range(len(edges) - 1)])
    return 0.5 * (edges[1:] + edges[:-1]), out


print(
    "ppm at R100: largest |difference| in the band / with the band's median removed (a free offset). deep: largest\n"
    "abundance difference at 1 and 10 bar; bottom = a bottom error, states = two certified states, "
    "uncert = not certified"
)
for a_path in sorted(RES.glob("*_100_Tint*.npz")):
    b_path = RES / a_path.name.replace("_100_", "_1000_", 1)
    if not b_path.exists():
        print(f"{a_path.stem[:44]:44s} no 1000 bar result")
        continue
    a, b = np.load(a_path), np.load(b_path)
    wl, da = binned(a["wl_um"], a["depth"])
    _, db = binned(b["wl_um"], b["depth"])
    diff = (da - db) * 1e6
    cells = []
    for lo, hi in BANDS.values():
        m = (wl >= lo) & (wl < hi) & np.isfinite(diff)
        cells.append(
            f"{np.abs(diff[m]).max():6.1f}/{np.abs(diff[m] - np.median(diff[m])).max():6.1f}"
            if m.any()
            else "   nan/   nan"
        )
    # A bottom error is a column-wide offset: it shows in the deep abundances. A difference only higher up is two
    # certified states of one column (notes "Warm starts").
    sp = list(a["species"])
    xa, xb = (d["y"] * d["gas_mask"] / (d["y"] * d["gas_mask"]).sum(1, keepdims=True) for d in (a, b))
    deep = 0.0
    for p_ref in (10.0, 1.0):
        i, j = int(np.argmin(np.abs(a["p_bar"] - p_ref))), int(np.argmin(np.abs(b["p_bar"] - p_ref)))
        for s_ in DEEP_SPECIES:
            n = sp.index(s_)
            if max(xa[i, n], xb[j, n]) > X_MIN:
                deep = max(deep, abs(np.log10(max(xa[i, n], 1e-300) / max(xb[j, n], 1e-300))))
    kind = "bottom" if deep > DEEP_DEX else "states"
    if not (a["certified"] and b["certified"]):
        kind = "uncert"
    print(
        f"{a_path.stem.replace('_lnZ+0.0', '')[:44]:44s} T(100 bar) {float(a['T'][0]):5.0f} K "
        f"T(1000) {float(b['T'][0]):5.0f} "
        f"deep {deep:4.2f} dex {kind} | " + " | ".join(cells)
    )
print("bands: " + ", ".join(BANDS))
