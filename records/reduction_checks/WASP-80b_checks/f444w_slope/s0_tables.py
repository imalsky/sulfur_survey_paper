"""Step 0: the published tables against each other and against ours (production emcee), on the 73 common bins.

Eureka! table (pass-bar reference, Zenodo 25105532) vs Pegasus Gaussian-spot table (paper's fiducial, Zenodo 24953069).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fitlib80 import PAPER, bar_slope, production  # noqa: E402

RAW = f"{PAPER}/records/published_spectra/raw"
EUR = (
    f"{RAW}/zenodo_25105532_WASP-80b_NIRCam_MIRI_ecf/unpacked/final_EurekaResults/final_EurekaResults/"
    "EurekaSpectra/Bell_WASP80b_F444W_dl015_Bell_v2.dat"
)
PEG = f"{RAW}/zenodo_24953069/WASP80b_transmission_NIRCam444_gaussian_spot.txt"
REF = f"{PAPER}/records/published_spectra/pass_bar_references/WASP-80b/F444W_Triantafillides.csv"

eur = np.loadtxt(EUR)
peg = np.loadtxt(PEG, skiprows=1)
ref = pd.read_csv(REF)
print("Eureka rows", len(eur), "first/last centre", eur[0, 0], eur[-1, 0])
print("Pegasus rows", len(peg), "first/last centre", peg[0, 0], peg[-1, 0])
print("reference rows", len(ref))
print("reference depth == Eureka depth: max |d| %.3g" % np.max(np.abs(ref["rp/rs"] ** 2 - eur[:, 2])))

ours = production()
wave = ours["wave"].to_numpy()


def pick(tab):
    idx = [int(np.flatnonzero(np.isclose(tab[:, 0], w, atol=1e-5))[0]) for w in wave]
    return tab[idx, 2] * 1e6, tab[idx, 3] * 1e6


d_e, e_e = pick(eur)
d_p, e_p = pick(peg)
d_o, e_o = ours["d"].to_numpy(), ours["e"].to_numpy()
rows = []
for name, a, ea, b, eb in (
    ("ours-Eureka (the bar)", d_o, e_o, d_e, e_e),
    ("ours-Pegasus", d_o, e_o, d_p, e_p),
    ("Eureka-Pegasus", d_e, e_e, d_p, e_p),
):
    s = bar_slope(wave, a, ea, b, eb)
    rows.append({"pair": name, **{k: round(float(v), 3) for k, v in s.items()}})
    print(name, rows[-1])
pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent / "logs" / "s0_tables.csv", index=False)

# Table mean against Table 1's broadband F444W Rp/R* 0.17147 (depth 29402 ppm)
w = 1 / e_e**2
print(
    "Eureka weighted mean depth %.0f ppm (all 77: %.0f); Pegasus %.0f; Table 1 white %.0f; ours %.0f"
    % (
        np.sum(w * d_e) / np.sum(w),
        np.average(eur[:, 2], weights=1 / eur[:, 3] ** 2) * 1e6,
        np.average(d_p, weights=1 / e_p**2),
        0.17147**2 * 1e6,
        np.average(d_o, weights=1 / e_o**2),
    )
)
print("median errors: ours %.1f, Eureka %.1f, Pegasus %.1f ppm" % (np.median(e_o), np.median(e_e), np.median(e_p)))
