"""Compare each band's quadratic coefficients from a stellar model as written and from it resampled finely.

usage: band_rows.py LABEL BINS_FILE MODEL_FILE LD_DIR MODE

BINS_FILE is a driver bins file (lower and upper edge in um), MODEL_FILE a model written by
code/reduction_pipeline/prefetch_ld.py, LD_DIR the ExoTiC-LD data folder and MODE its instrument mode.
ExoTiC-LD integrates a band over the model rows inside it, and takes the nearest row when fewer than two are inside
(ld_computation.py, `_integrate_I_mu`). The resampled model, linear in wavelength with NFINE points per model
interval, has rows in every band, so the difference measures what the model's coarse wavelength grid costs.
"""

import sys

import numpy as np
from exotic_ld import StellarLimbDarkening

NFINE = 40  # points per model wavelength interval in the resampled model
AA_PER_UM = 1e4
MU_MIN = 0.1  # Eureka!'s `minmu` in the driver's Stage 4 template
PAD_AA = 500.0  # model rows kept beyond the first and last band, in angstroms


def main() -> None:
    """Print the row counts and coefficient differences of one bins file."""
    label, bins, model, direc, mode = sys.argv[1:6]
    lo, hi = np.loadtxt(bins, unpack=True)
    ends = np.append(lo[1:], hi[-1])  # Eureka! 1.4: a band runs from a lower edge to the next lower edge
    wave = np.genfromtxt(model, skip_header=2, usecols=[0]) * AA_PER_UM
    mus = np.flip(np.genfromtxt(model, skip_header=1, max_rows=1))
    inten = np.flip(np.genfromtxt(model, skip_header=2)[:, 1:], axis=1)

    def coeffs(wv: np.ndarray, it: np.ndarray) -> np.ndarray:
        sld = StellarLimbDarkening(
            ld_data_path=direc, ld_model="custom", custom_wavelengths=wv, custom_mus=mus, custom_stellar_model=it
        )
        return np.array(
            [sld.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN) for a, b in zip(lo_aa, end_aa, strict=True)]
        )

    # Eureka! extends the G395H throughput blueward itself (generate_LD.py); this check keeps to the shipped range
    tw = StellarLimbDarkening(
        ld_data_path=direc, ld_model="custom", custom_wavelengths=wave, custom_mus=mus, custom_stellar_model=inten
    )._read_sensitivity_data(mode)[0]
    inside = (lo * AA_PER_UM >= tw[0]) & (ends * AA_PER_UM <= tw[-1])
    lo_aa, end_aa = lo[inside] * AA_PER_UM, ends[inside] * AA_PER_UM
    keep = (wave > lo_aa[0] - PAD_AA) & (wave < end_aa[-1] + PAD_AA)
    kept = wave[keep]
    fine_wave = np.unique(
        np.concatenate([np.linspace(a, b, NFINE, endpoint=False) for a, b in zip(kept[:-1], kept[1:], strict=True)])
    )
    fine = np.column_stack([np.interp(fine_wave, wave, inten[:, k]) for k in range(mus.size)])
    as_written, resampled = coeffs(wave, inten), coeffs(fine_wave, fine)
    rows = np.array([np.sum((wave > a) & (wave < b)) for a, b in zip(lo_aa, end_aa, strict=True)])
    diff = as_written - resampled
    print(
        f"{label}: {lo_aa.size} bands checked, {np.sum(np.logical_not(inside))} outside the shipped throughput; "
        f"rows per band min {rows.min()} median {int(np.median(rows))} max {rows.max()}; "
        f"all finite {bool(np.isfinite(as_written).all())}"
    )
    for name, m in (
        ("0 rows", rows == 0),
        ("1 row", rows == 1),
        ("2-3 rows", (rows >= 2) & (rows <= 3)),
        ("4+ rows", rows >= 4),
    ):
        if m.any():
            rms = np.sqrt(np.mean(diff[m] ** 2, axis=0))
            print(
                f"  {name:9s} {m.sum():4d} bands: max |du1| {np.abs(diff[m, 0]).max():.5f}  "
                f"max |du2| {np.abs(diff[m, 1]).max():.5f}  rms du1 {rms[0]:.5f} du2 {rms[1]:.5f}"
            )
    i = int(np.argmax(np.abs(diff).sum(axis=1)))
    print(
        f"  worst band {lo_aa[i] / AA_PER_UM:.4f}-{end_aa[i] / AA_PER_UM:.4f} um, rows {rows[i]}: "
        f"as written {as_written[i].round(5)}, resampled {resampled[i].round(5)}"
    )


if __name__ == "__main__":
    main()
