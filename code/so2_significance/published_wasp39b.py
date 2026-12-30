"""Write the two published WASP-39b spectra as run folders for ``gas_removal.py``, to compare with the papers' sigma.

    python published_wasp39b.py OUT_FOLDER

- ``w39b_prism``: NIRSpec PRISM, the FIREFLy reduction of Rustamkulov et al. 2023, 2.7 sigma for SO2.
- ``w39b_g395h``: NIRSpec G395H, the weighted average of Alderson et al. 2023, 4.8 sigma for SO2.

Planet and priors are the survey's for WASP-39b, with the power-law cloud alone, as neither spectrum reaches the
silicate feature near 10 um. The papers fitted no offset between detectors, so each spectrum is one group.
"""

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import yaml

ROOT = Path("/home/imalsky/VULCAN_Project")
SPEC = ROOT / "vulcan-retrieval/runs/survey/wasp39b_all.yaml"
RAW = ROOT / "sulfur_survey_paper/records/published_spectra/raw"
PRISM = RAW / "zenodo_7388032_WASP-39b_PRISM_ERS/unpacked/W39_PRISM_data/transit_spectra/FIREFLy_transit_spec.h5"
G395H = RAW / "WASP-39b/WASP_39_b_3.11466_5077_1.tbl"
WL_MIN_UM = 1.02  # the survey's blue edge: the model has no Na or K


def prism() -> tuple[np.ndarray, ...]:
    """Return bin edges (um), depths and errors; the file gives centres only, so the edges are the midpoints."""
    with h5py.File(PRISM) as f:
        wl, depth, error = (f[k][:] for k in ("wavelength", "transit_depth", "transit_depth_uncertainty"))
    middle = (wl[1:] + wl[:-1]) / 2
    edges = np.concatenate([[2 * wl[0] - middle[0]], middle, [2 * wl[-1] - middle[-1]]])
    return edges[:-1], edges[1:], depth, error


def g395h() -> tuple[np.ndarray, ...]:
    """Return bin edges (um), depths and errors; the archive table is in per cent."""
    rows = [line.split()[:4] for line in G395H.read_text().splitlines() if line[:1] == " "]
    wl, width, depth, error = np.array(rows, float).T
    return wl - width / 2, wl + width / 2, depth / 100, error / 100


def main(out: Path) -> None:
    """Write both folders."""
    config = yaml.safe_load(SPEC.read_text())["config"] | {"mie_species": None, "offset_reference": "all"}
    for name, read in {"w39b_prism": prism, "w39b_g395h": g395h}.items():
        lo, hi, depth, sigma = (v[read()[0] >= WL_MIN_UM] for v in read())
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "config.json").write_text(json.dumps(config, indent=1))
        group = np.full(lo.size, "all")
        np.savez(folder / "observations.npz", wl_lo=lo, wl_hi=hi, depth=depth, sigma=sigma, group=group)
        print(f"{name}: {lo.size} bins, {lo[0]:.3f} to {hi[-1]:.3f} um, median error {np.median(sigma) * 1e6:.0f} ppm")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
