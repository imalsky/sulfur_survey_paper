"""Steps at the edges of NIRCam's amplifiers (2.893 and 3.391 um) in the differences of published and our spectra.

Each pair is averaged on the bins of our F322W2 spectrum of that planet and its difference is fitted by a constant and
two steps. Pairs from the same exposure share their photon noise, so their errors come from the scatter about the fit.
Run from the top of the repository.
"""

from pathlib import Path

import numpy as np
from w107_light_curves import fit_terms

EDGES_UM = (2.893, 3.391)
OURS, RAW = Path("data/inhouse_reductions"), Path("records/published_spectra/raw")
WELBANKS = RAW / "zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults/FinalSpectra"
Spectrum = tuple[np.ndarray, np.ndarray, np.ndarray]  # wavelength (um), depth (ppm), error (ppm)


def our_table(visit: str, name: str) -> np.ndarray:
    """Return wavelength, bin edges, Rp/R* and its two errors, by row, of one of our R = 100 spectra."""
    return rp_table(OURS / visit / "spectrum" / f"{name}_R100.csv")


def rp_table(path: Path) -> np.ndarray:
    """Return the columns of a table of Rp/R*."""
    return np.loadtxt(path, delimiter=",", skiprows=1, usecols=range(1, 7), unpack=True)


def ours(visit: str, name: str) -> Spectrum:
    """Read one of our R = 100 spectra."""
    return depths_of(our_table(visit, name))


def depths_of(table: np.ndarray) -> Spectrum:
    """Turn the columns of a table of Rp/R* into depths."""
    wave, _, _, ratio, low, high = table
    return wave, 1e6 * ratio**2, 1e6 * ratio * (low + high)


def archive(path: str) -> Spectrum:
    """Read a table of the NASA Exoplanet Archive."""
    rows = [line for line in (RAW / path).read_text().splitlines() if not line.startswith("\\")]
    names = [name.strip() for name in rows[0].strip("|").split("|")]
    ends = [i for i, letter in enumerate(rows[0]) if letter == "|"]
    cells = [[row[a:b].strip() for a, b in zip(ends[:-1], ends[1:], strict=True)] for row in rows if row[0] != "|"]
    column = {name: [cell[i] for cell in cells] for i, name in enumerate(names)}
    wave, depth, error = (np.array(column[k], float) for k in ("CENTRALWAVELNG", "PL_TRANDEP", "PL_TRANDEPERR1"))
    return wave, 1e4 * depth, 1e4 * error


def text(name: str) -> Spectrum:
    """Read a spectrum of the record of Welbanks et al. 2024."""
    wave, _, depth, error = np.loadtxt(WELBANKS / name, unpack=True)
    return wave, 1e6 * depth, 1e6 * error


def compare(label: str, planet: str, first: Spectrum, second: Spectrum, *, same: bool) -> None:
    """Fit first minus second."""
    centre, lows, highs = our_table(f"{planet}_F322W2", "F322W2_NRCALONG")[:3]
    value, error = [], []
    for wave, depth, sigma in (first, second):
        part = [(wave >= a) & (wave < b) for a, b in zip(lows, highs, strict=True)]
        value.append(np.array([np.average(depth[k], weights=sigma[k] ** -2) if k.any() else np.nan for k in part]))
        error.append(np.array([(sigma[k] ** -2).sum() ** -0.5 if k.any() else np.nan for k in part]))
    y, spread = value[0] - value[1], np.hypot(*error)
    use = np.isfinite(y) & (centre > 2.6) & (centre < 3.8)
    y, cov, centre = y[use], np.diag(spread[use] ** 2), centre[use]
    design = np.c_[np.ones_like(centre), centre > EDGES_UM[0], centre > EDGES_UM[1]].astype(float)
    flat = fit_terms(y, cov, design[:, :1])[0]
    chi2, step, sigma = fit_terms(y, cov, design)
    if same:
        factor = chi2 / (len(y) - 3)
        flat, chi2, sigma = flat / factor, chi2 / factor, sigma * np.sqrt(factor)
    print(
        f"{label:46s} {step[1]:+5.0f} +- {sigma[1]:3.0f}, {step[2]:+5.0f} +- {sigma[2]:3.0f} ppm; "
        f"chi2 {flat:5.1f} -> {chi2:5.1f}, {len(y)} bins{' (errors from scatter)' if same else ''}"
    )


nrs1 = ours("WASP-107b_G395H", "G395H_NRS1")
eureka = text("NIRCam_F322W2_Fiducial_Eureka_Spectrum.txt")
tshirt = text("tshirt_NIRCamSpectra/NIRCam_F322W2_tshirt_Spectrum.txt")
pegasus = text("Pegasus_NIRCamSpectra/NIRCam_F322W2_Pegasus_Spectrum.txt")
own = ours("WASP-107b_F322W2", "F322W2_NRCALONG")
sing = archive("WASP-107b/WASP_107_b_3.12045_5452_1.tbl")
for name, spectrum in (("ours", own), ("Eureka!", eureka), ("Pegasus", pegasus), ("tshirt", tshirt)):
    compare(f"WASP-107b {name} minus our NRS1", "WASP-107b", spectrum, nrs1, same=False)
    compare(f"WASP-107b {name} minus Sing NRS1", "WASP-107b", spectrum, sing, same=False)
for name, spectrum in (("ours", own), ("Pegasus", pegasus), ("tshirt", tshirt)):
    compare(f"WASP-107b {name} minus Eureka!, same exposure", "WASP-107b", spectrum, eureka, same=True)
carter = {k: archive(f"WASP-39b/WASP_39_b_3.11466_5502_{i}.tbl") for k, i in (("F322W2", 1), ("NRS1", 4), ("PRISM", 6))}
w39 = ours("WASP-39b_F322W2", "F322W2_NRCALONG")
compare("WASP-39b ours minus our NRS1", "WASP-39b", w39, ours("WASP-39b", "G395H_NRS1"), same=False)
compare("WASP-39b ours minus Carter PRISM", "WASP-39b", w39, carter["PRISM"], same=False)
compare("WASP-39b Carter F322W2 minus NRS1", "WASP-39b", carter["F322W2"], carter["NRS1"], same=False)
compare("WASP-39b Carter F322W2 minus PRISM", "WASP-39b", carter["F322W2"], carter["PRISM"], same=False)
compare("WASP-39b Carter NRS1 minus PRISM", "WASP-39b", carter["NRS1"], carter["PRISM"], same=False)
for planet, name, table in (
    ("WASP-39b", "Ahrer 2023", "WASP-39b/WASP_39_b_3.11466_5040_1.tbl"),
    ("WASP-80b", "Bell 2023", "WASP-80b/WASP_80_b_3.11585_5432_1.tbl"),
    ("HD189733b", "Fu 2024", "HD189733b/HD_189733_b_3.11185_5430_1.tbl"),
    ("HD189733b", "Zhang 2025", "HD189733b/HD_189733_b_3.11185_5532_1.tbl"),
    ("HD209458b", "Xue 2024 Eureka!", "HD209458b/HD_209458_b_3.11218_5413_50.tbl"),
    ("HD209458b", "Xue 2024 SPARTA", "HD209458b/HD_209458_b_3.11218_5413_51.tbl"),
):
    mine = ours(f"{planet}_F322W2", "F322W2_NRCALONG")
    compare(f"{planet} {name} minus ours, same exposure", planet, archive(table), mine, same=True)
beatty = rp_table(Path("records/published_spectra/pass_bar_references/GJ3470b/F322W2_R100.csv"))
mine = ours("GJ3470b_F322W2", "F322W2_NRCALONG")
compare("GJ3470b Beatty 2024 minus ours, same exposure", "GJ3470b", depths_of(beatty), mine, same=True)
