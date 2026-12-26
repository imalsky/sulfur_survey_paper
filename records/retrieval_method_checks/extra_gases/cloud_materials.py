"""Which published cloud or haze materials have the absorption band that WASP-107b's MIRI spectrum asks for?

usage: python cloud_materials.py FOLDER START COUNTS NOISE NK_FOLDER...   (petitRADTRANS python; about 2 min)
FOLDER, START and COUNTS are those of band_shapes.py, NOISE the file with simulated MIRI depths. Each NK_FOLDER holds
tables of wavelength (um), n and k: those of gCMCRT (github.com/ELeeAstro/gCMCRT, data/nk_tables) and of LX-MIE
(github.com/NewStrangeWorlds/LX-MIE, compilation).
The gases stay at the best fit with CS2 and a Gaussian cloud band (GASES). The band is replaced by the absorption of
grains much smaller than the wavelength, for one material and for every pair, with free amounts and a free offset.
A depth with an opacity k added is H ln(exp(d0 / H) + k), H fitted to three full models with the Gaussian band.
"""

import itertools
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize

NOISE, NK = Path(sys.argv[4]), [Path(a) for a in sys.argv[5:]]
sys.argv[4:] = ["1"]
import band_shapes as bs

GASES = {  # the fourth fit of band_shapes_jobs.jsonl
    "ln_r": -0.01, "mass": 1.0, "log_cloud": -2.26, "cloud_slope": 0.0, "log_so2": -5.11, "H2O": -1.71, "CO": -2.64,
    "CO2": -3.48, "CH4": -6.5, "NH3": -12.0, "HCN": -11.99, "H2S": -3.62, "t": 442.94, "CS2": -5.6, "log_mie": -10.9,
    "log_r_mie": -2.0,
}  # fmt: skip
CENTRE, WIDTH, PEAK = 8.68, 1.21, -1.30  # um, um, log10 cm^2/g
MASS_PER_VOLUME = {"S8": 2.07, "ZnS": 4.09}  # g/cm^3, for the mass share it would need
ICES = ("CH4", "CO2", "CO_", "CH3OH", "C2H6O", "H2O", "NH3", "NH4SH")  # not solid at the planet's 450 K


def absorption(path, lo, hi):
    """Return a small sphere's absorption (6 pi Im((m^2-1)/(m^2+2)) / wavelength, 1/cm) in each bin, or None."""
    rows = []
    for line in path.read_text(errors="replace").splitlines():
        try:
            row = [float(x) for x in line.split()[:3]]
        except ValueError:
            continue
        if len(row) == 3:
            rows.append(row)
    if not rows:
        return None
    wl, n, k = np.array(sorted(rows)).T
    if wl[-1] < 11:  # um: the table must reach the end of the band
        return None
    x = np.linspace(4.5, 12.5, 1600)
    m2 = (np.interp(x, wl, n) + 1j * np.interp(x, wl, k)) ** 2
    q = 6 * np.pi * ((m2 - 1) / (m2 + 2)).imag / (x * 1e-4)
    return np.array([q[(x >= a) & (x < b)].mean() for a, b in zip(lo, hi)])


fit = bs.Fit({})
at = {
    v: fit.depth(GASES | {"band_um": CENTRE, "band_width": WIDTH, "band_log_k": v})[bs.MIRI] * 1e6
    for v in (-7, -2, PEAK, -0.6)
}
lo, hi, y = bs.O["wl_lo"][bs.MIRI], bs.O["wl_hi"][bs.MIRI], bs.Y[bs.MIRI] * 1e6
band, d0 = np.exp(-0.5 * (((lo + hi) / 2 - CENTRE) / WIDTH) ** 2), at[-7]
draws = np.loadtxt(NOISE, delimiter=",")
n, one = len(draws), np.ones(len(y))
inv = np.linalg.inv(np.cov(draws.T)) * (n - len(y) - 2) / (n - 1)  # Hartlap et al. 2007
inv -= np.outer(inv @ one, one @ inv) / (one @ inv @ one)  # a free offset


def depth(k, scale):
    """Return the depths (ppm) with opacity ``k`` (of any unit) added."""
    return scale * np.log(np.exp((d0 - d0.max()) / scale) + k) + d0.max()


def misses(q):
    """Return the short formula's errors on the three models with the Gaussian band."""
    return np.concatenate([depth(10 ** (q[1] + v - PEAK) * band, 100 * q[0]) - at[v] for v in at if v > -7])


r = least_squares(misses, [2, -1])
SCALE, UNIT = 100 * r.x[0], 10 ** (r.x[1] - PEAK)  # ppm; the formula's opacity unit per cm^2/g
print(f"H {SCALE:.0f} ppm; the short formula is within {np.std(r.fun):.0f} ppm (rms) of the full models")


def best(*shapes):
    """Return the least chi-square for free amounts of the shapes, and the amounts."""

    def chi2(q):
        e = y - depth(sum(10**a * k for a, k in zip(q, shapes)), SCALE)
        return e @ inv @ e

    starts = itertools.product((-2.5, -1, 0.5), repeat=len(shapes))
    r = min(
        (minimize(chi2, s, method="Nelder-Mead", options={"xatol": 0.01, "fatol": 0.02}) for s in starts),
        key=lambda r: r.fun,
    )
    return r.fun, 10**r.x


tables = {}
for path in sorted(p for f in NK for p in f.glob("*.dat") if not p.name.startswith(ICES)):
    k = absorption(path, lo, hi)
    if k is not None:
        tables[f"{path.stem} ({path.parent.name})"] = k
shape = {name: np.clip(k / k.max(), 1e-9, None) for name, k in tables.items()}
e = y - d0
print(f"chi-square of MIRI's 20 bins, simulated noise: no cloud {e @ inv @ e:.1f}, Gaussian band {best(band)[0]:.1f}")
print(f"one material, of {len(shape)}:")
for c, name in sorted((best(k)[0], name) for name, k in shape.items()):
    print(f"  {c:.1f} {name}")
pairs = []
for a, b in itertools.combinations(shape, 2):
    c, amounts = best(shape[a], shape[b])
    pairs.append((c, a, b, amounts))
pairs.sort(key=lambda p: p[0])
print(f"the best 20 of {len(pairs)} pairs, with the mass share needed where the density is listed:")
for c, a, b, amounts in pairs[:20]:
    share = [
        f"{x / UNIT / (tables[m].max() / MASS_PER_VOLUME[m.split()[0]]):.3f} of the gas mass"
        for m, x in zip((a, b), amounts)
        if m.split()[0] in MASS_PER_VOLUME
    ]
    print(f"  {c:.1f} {a} + {b}", *share)
