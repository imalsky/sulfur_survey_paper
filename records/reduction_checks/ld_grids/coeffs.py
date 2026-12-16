"""Quadratic limb-darkening coefficients of every survey visit's bins, from each ExoTiC-LD grid, as Eureka! makes them.

usage: taskset -c 38 <eureka python> -E -s coeffs.py PLANET... (writes coeffs_<planet>.csv; print to coeffs.log)

Each value comes from Eureka! 1.4's own Stage 4 function (S4_generate_lightcurves/generate_LD.py:exotic_ld), so
its throughput extrapolations for F444W and G395H (generate_LD.py:111-152) are included. Variants: "<grid>" is
the nearest node, what Eureka! uses; "<grid>_tri" is ExoTiC-LD's trilinear interpolation; "mps1_at_stagger_node"
is MPS-ATLAS set 1 at the Stagger node's parameters, which splits the Stagger offset into node distance and model
physics. Bin -1 is the segment's white-light value. WASP-80b also gets its baseline's native bins ("_native").
A bin outside the stellar model's or the throughput's wavelength range is refused, not zero-filled. Only the
quadratic law is computed: the other five laws Eureka! fits per bin are replaced by NaN (they are not used).
"""

# ruff: noqa: T201 - a script: it reports by printing

import csv
import functools
import sys
from collections.abc import Callable
from types import SimpleNamespace

import numpy as np
import pandas as pd
from eureka.S4_generate_lightcurves import generate_LD
from exotic_ld import StellarLimbDarkening
from survey_setup import LD_DATA, MODES, OUT, VISITS, segments, stars

VARIANTS = {
    "stagger": ("stagger", "nearest"),
    "kurucz": ("kurucz", "nearest"),
    "mps1": ("mps1", "nearest"),
    "mps2": ("mps2", "nearest"),
    "kurucz_tri": ("kurucz", "trilinear"),
    "mps1_tri": ("mps1", "trilinear"),
    "mps2_tri": ("mps2", "trilinear"),
}
NATIVE_VARIANTS = ["stagger", "mps1_tri", "mps2"]
MIN_MU = 0.1  # templates/S4.ecf minmu
AA_PER_UM = 1e4
# Throughput reach after Eureka!'s extrapolation, um: F444W to 5.045 (generate_LD.py:122), G395H from 2.733 (:143).
EXTENDED = {("nircam", "F444W"): (None, 5.045), ("nirspec", "G395H"): (2.733, None)}
THROUGHPUT_FILE = {
    "F322W2": "JWST_NIRCam_F322W2",
    "F444W": "JWST_NIRCam_F444",
    "LRS": "JWST_MIRI_LRS",
    "G395H": "JWST_NIRSpec_G395H",
    "G395M": "JWST_NIRSpec_G395M",
    "PRISM": "JWST_NIRSpec_prism",
}
# WASP-80b baseline bins (Zenodo 25105532, S4 control files): (mode, lo, hi, nspecchan).
NATIVE = [("F322W2", 2.45, 3.95, 100), ("F444W", 3.89, 5.045, 77), ("MIRI", 5.0, 12.0, 28)]


class _Log:
    def writelog(self, msg: str, mute: bool = False) -> None:  # noqa: ARG002 - Eureka!'s interface
        print(msg)


def _nan(n: int) -> Callable[..., tuple[float, ...]]:
    return lambda *_a, **_k: (np.nan,) * n


@functools.cache
def _sld(mh: float, teff: float, logg: float, grid: str, interp: str) -> StellarLimbDarkening:
    sld = StellarLimbDarkening(mh, teff, logg, grid, str(LD_DATA), interpolate_type=interp, verbose=0)
    sld.compute_linear_ld_coeffs = _nan(1)
    sld.compute_kipping_ld_coeffs = sld.compute_squareroot_ld_coeffs = _nan(2)
    sld.compute_3_parameter_non_linear_ld_coeffs = _nan(3)
    sld.compute_4_parameter_non_linear_ld_coeffs = _nan(4)
    return sld


def _throughput_range(inst: str, filt: str, order: int | None) -> tuple[float, float]:
    name = f"JWST_NIRISS_SOSSo{order}" if inst == "niriss" else THROUGHPUT_FILE[filt]
    w = np.loadtxt(LD_DATA / f"Sensitivity_files/{name}_throughput.csv", skiprows=1, delimiter=",")[:, 0]
    lo, hi = w[0] / AA_PER_UM, w[-1] / AA_PER_UM
    ext_lo, ext_hi = EXTENDED.get((inst, filt), (None, None))
    return (ext_lo or lo, ext_hi or hi)


def coefficients(
    star: tuple[float, float, float],
    mode: str,
    edges: np.ndarray,
    variant: str,
    at: tuple[float, float, float] | None = None,
) -> np.ndarray:
    """Return quadratic (u1, u2) per bin, then the white-light pair, for one segment.

    Parameters
    ----------
    star : (Teff K, logg dex, M/H dex)
    mode : str
        Key of survey_setup.MODES.
    edges : ndarray [nbin + 1]
        Contiguous bin edges, um.
    variant : str
        Key of VARIANTS.
    at : (Teff, logg, M/H), optional
        Model parameters to use instead of the star's.

    Returns
    -------
    ndarray [nbin + 1, 2]
        u1, u2 of each bin, the last row for the whole segment.
    """
    inst, filt, order, _ = MODES[mode]
    grid, interp = VARIANTS[variant]
    teff, logg, mh = at or star
    sld = _sld(mh, int(teff), logg, grid, interp)
    s_lo, s_hi = sld.stellar_wavelengths[[0, -1]] / AA_PER_UM
    t_lo, t_hi = _throughput_range(inst, filt, order)
    if edges[0] < max(s_lo, t_lo) or edges[-1] > min(s_hi, t_hi):
        raise ValueError(
            f"{mode} {edges[0]:.3f}-{edges[-1]:.3f} um is outside {variant} ({s_lo:.3f}-{s_hi:.3f}) "
            f"or the throughput ({t_lo:.3f}-{t_hi:.3f}); narrow the bins"
        )
    generate_LD.StellarLimbDarkening = functools.partial(_patched, interp=interp)
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst=inst,
        filter=filt,
        s4_order=order,
        metallicity=mh,
        teff=teff,
        logg=logg,
        exotic_ld_grid=grid,
        exotic_ld_direc=str(LD_DATA),
        minmu=MIN_MU,
        isplots_S4=0,
        verbose=False,
        wave_low=list(edges[:-1]),
        wave_hi=list(edges[1:]),
        nspecchan=len(edges) - 1,
        wave_min=edges[0],
        wave_max=edges[-1],
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    quad = generate_LD.exotic_ld(meta, spec, _Log())[1]
    meta.nspecchan = 1
    white = generate_LD.exotic_ld(meta, spec, _Log(), white=True)[1]
    return np.vstack([quad, white])


def _patched(mh: float, teff: float, logg: float, grid: str, direc: str, interp: str) -> StellarLimbDarkening:
    del direc  # Eureka! passes the data folder; _sld always uses LD_DATA
    return _sld(mh, int(teff), logg, grid, interp)


def main(planets: list[str]) -> None:
    """Compute and write the coefficients of the named planets."""
    cov = pd.read_csv(OUT / "coverage.csv")
    rows = []
    for planet, s in stars().items():
        if planet not in planets:
            continue
        star = (s.teff, s.logg, s.mh)
        node = cov[(cov.planet == planet) & (cov.grid == "stagger")].iloc[0]
        at_node = (float(node.node_teff), float(node.node_logg), float(node.node_mh))
        jobs = [(m, k, e, v, None) for m, _, _ in VISITS[planet] for k, e in enumerate(segments(m)) for v in VARIANTS]
        jobs += [
            (m, k, e, "mps1_at_stagger_node", at_node) for m, _, _ in VISITS[planet] for k, e in enumerate(segments(m))
        ]
        if planet == "WASP-80b":
            jobs += [
                (m + "_native", 0, np.linspace(lo, hi, n + 1), v, None)
                for m, lo, hi, n in NATIVE
                for v in NATIVE_VARIANTS
            ]
        for mode, seg, edges, variant, at in jobs:
            base = mode.removesuffix("_native")
            u = coefficients(star, base, edges, "mps1" if at else variant, at)
            for b, (u1, u2) in enumerate(u):
                white = b == len(u) - 1
                rows.append(
                    {
                        "planet": planet,
                        "mode": mode,
                        "segment": seg,
                        "bin": -1 if white else b,
                        "lo_um": edges[0] if white else edges[b],
                        "hi_um": edges[-1] if white else edges[b + 1],
                        "variant": variant,
                        "u1": u1,
                        "u2": u2,
                    }
                )
            print(f"{planet} {mode} seg {seg} {variant}: {len(u) - 1} bins, white {u[-1].round(4)}", flush=True)
    for planet in planets:
        with (OUT / f"coeffs_{planet.replace(' ', '')}.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(r for r in rows if r["planet"] == planet)
    print(f"wrote {len(rows)} rows")


if __name__ == "__main__":
    main(sys.argv[1:])
