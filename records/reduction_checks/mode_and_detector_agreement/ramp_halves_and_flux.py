"""NIRSpec G395H: depths from the early and late halves of the ramp, against the flux, on WASP-107b and HAT-P-1b.

Fits early minus late, as a fraction of the depth, by a line in the column flux, and asks NIRCam whether our spectra
need that line added (k = 1: the depth at low signal; k = 0: our full ramp), with and without steps where NIRCam's
amplifiers meet. Reads the spectra of a test copy of the reduction (made as in nrs1_test_copy.py; HAT-P-1b has 19
groups, so its halves are groups 1-9 and 11-19). Usage, from the top of the repository:
python <this file> <folder with <planet>_<detector>_<all, early or late>_hw4_spec.npz>
"""

import sys
from pathlib import Path

import numpy as np
import w107_light_curves as lc

PERIOD_DAY = {"WASP-107b": 5.7214742, "HAT-P-1b": 4.46529976, "WASP-39b": 4.0552941}
CLIPS = {"WASP-107b": [(0, 1), (803, 840)], "HAT-P-1b": [(0, 1)], "WASP-39b": [(0, 1)]}
FOLDER = {"WASP-107b": "WASP-107b_G395H", "HAT-P-1b": "HAT-P-1b", "WASP-39b": "WASP-39b"}
OUT_OF_TRANSIT_DAY = 0.0625
WIDE_UM = {"nrs1": np.append(np.arange(2.8, 3.65, 0.1), 3.7), "nrs2": np.append(np.arange(3.85, 5.05, 0.1), 5.15)}
AMPLIFIER_EDGES_UM = (2.893, 3.391)
FLUX_UNIT = 1e5  # electrons per column and integration


def column_flux(visit: lc.Visit, flux: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Return the median out-of-transit flux of the columns in each bin, in FLUX_UNIT."""
    out = np.nanmedian(flux[abs(visit.time_day) > OUT_OF_TRANSIT_DAY], axis=0)
    pairs = zip(edges[:-1], edges[1:], strict=True)
    return np.array([np.nanmedian(out[(visit.wave_um >= a) & (visit.wave_um < b)]) for a, b in pairs]) / FLUX_UNIT


def show(values: np.ndarray, digits: int = 0) -> str:
    """Format an array on one line."""
    return " ".join(f"{value:.{digits}f}" for value in values)


folder = Path(sys.argv[1])
fraction, error, flux = [], [], []
for planet in ("WASP-107b", "HAT-P-1b"):
    lc.PERIOD_DAY = PERIOD_DAY[planet]
    for detector, edges in WIDE_UM.items():
        visit = lc.load(FOLDER[planet], detector, CLIPS[planet])
        spectra = {
            arm: np.load(folder / f"{planet}_{detector}_{arm}_hw4_spec.npz")["optspec"].astype(float)
            for arm in ("all", "early", "late")
        }
        same = np.nanmax(abs(spectra["all"] / visit.flux - 1))
        change = lc.binned(visit, spectra["early"], edges) - lc.binned(visit, spectra["late"], edges)
        shift, cov = lc.depths(visit, change, edges, difference=True)
        depth, _ = lc.depths(visit, lc.binned(visit, spectra["all"], edges), edges)
        level = column_flux(visit, spectra["all"], edges)
        chi2, mean, mean_error = lc.fit_terms(shift, cov, np.ones((len(shift), 1)))
        print(f"{planet} {detector}: early minus late {mean[0]:+.0f} +- {mean_error[0]:.0f} ppm, chi2 of a constant")
        print(f"  {chi2:.1f} for {len(shift) - 1}; full ramp against production, largest change {same:.1e}")
        print(f"  steps from {edges[0]:.2f} um: {show(shift)} +- {show(np.sqrt(np.diag(cov)))}")
        print(f"  flux {show(level, 2)}")
        fraction.append(shift / depth)
        error.append(np.sqrt(np.diag(cov)) / depth)
        flux.append(level)
y, spread, level = (np.concatenate(part) for part in (fraction, error, flux))
line = np.c_[level, np.ones_like(level)]
for label, design in (("line in flux", line), ("in step with flux", line[:, :1]), ("constant", line[:, 1:])):
    chi2, value, _ = lc.fit_terms(y, np.diag(spread**2), design)
    print(f"early minus late, all four, {label}: chi2 {chi2:.1f} for {len(y) - design.shape[1]}")
_, law, law_error = lc.fit_terms(y, np.diag(spread**2), line)
print(f"law: ({law[0]:.4f} +- {law_error[0]:.4f}) x flux/1e5 e- {law[1]:+.4f} +- {law_error[1]:.4f} of the depth")

low, high = AMPLIFIER_EDGES_UM
fine = np.concatenate([np.linspace(2.8, low, 4)[:-1], np.linspace(low, high, 18)[:-1], np.linspace(high, 3.715, 12)])
steps_of = {}
for planet, mode, detector, edges in (
    ("WASP-107b", "F322W2", "nrs1", fine),
    ("WASP-39b", "F322W2", "nrs1", fine),
    ("WASP-107b", "F444W", "nrs2", np.linspace(3.9, 4.97, 22)),
):
    lc.PERIOD_DAY = PERIOD_DAY[planet]
    nirspec = lc.load(FOLDER[planet], detector, CLIPS[planet])
    nircam = lc.load(f"{planet}_{mode}", "nrcalong", [(0, 1)])
    a, a_cov = lc.depths(nircam, lc.binned(nircam, nircam.flux, edges), edges)
    b, b_cov = lc.depths(nirspec, lc.binned(nirspec, nirspec.flux, edges), edges)
    cov, one, centre = a_cov + b_cov, np.ones(len(a)), (edges[1:] + edges[:-1]) / 2
    added = b * (law[0] * column_flux(nirspec, nirspec.flux, edges) + law[1])
    steps = np.c_[centre > low, centre > high].astype(float)
    print(f"{planet} {mode} minus {detector}; k = 1 adds {added.min():.0f} to {added.max():.0f} ppm")
    models = {"offset": one[:, None], "offset, k": np.c_[one, added - added.mean()]}
    if detector == "nrs1":
        models |= {"offset, steps": np.c_[one, steps], "offset, k, steps": np.c_[one, added - added.mean(), steps]}
    for label, design in models.items():
        chi2, value, value_error = lc.fit_terms(a - b, cov, design)
        terms = ", ".join(f"{v:+.2f} +- {e:.2f}" for v, e in zip(value[1:], value_error[1:], strict=True))
        print(f"  {label}: chi2 {chi2:.1f} for {len(a) - design.shape[1]}  {terms}")
        if label == "offset, steps":
            steps_of[planet] = value[1:]
    if planet == "WASP-39b":
        chi2, _, _ = lc.fit_terms(a - b - steps @ steps_of["WASP-107b"], cov, one[:, None])
        print(f"  offset, and the steps of WASP-107b with nothing fitted: chi2 {chi2:.1f} for {len(a) - 1}")
        pairs = [(i, j) for i in range(1, len(a) - 1) for j in range(i + 2, len(a))]
        bin_number = np.arange(len(a))
        fits = [lc.fit_terms(a - b, cov, np.c_[one, bin_number >= i, bin_number >= j])[0] for i, j in pairs]
        chosen = lc.fit_terms(a - b, cov, models["offset, steps"])[0]
        print(f"  pairs of bin edges that fit better: {sum(f < chosen - 1e-6 for f in fits)} of {len(pairs)}")
