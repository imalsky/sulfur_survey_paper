"""A free-chemistry transmission model in petitRADTRANS: constant abundances, one temperature, one power-law cloud."""
from pathlib import Path

import numpy as np
from petitRADTRANS.chemistry.utils import get_species_molar_mass
from petitRADTRANS.radtrans import Radtrans

WORK = "/home/imalsky/VULCAN_Project/vulcan-forward/scratch/prt_midir/work"
KTAB = "/home/imalsky/VULCAN_Project/.prt-data/input_data/opacities/lines/correlated_k"
GASES = ["H2O", "CO", "CO2", "CH4", "NH3", "HCN", "SO2", "H2S"]
CIA = ["H2--H2", "H2--He"]
HE_OVER_H2 = 0.19384
P_REF, WL_CLOUD = 1e-3, 3.5  # bar and um, as the main fit
G_NEWTON = 6.6743e-8


def species():
    names = {}
    for g in GASES:
        iso = next(p for p in (Path(WORK) / "opacities/lines/correlated_k" / g).iterdir() if p.is_dir())
        f = next(iso.glob("*.h5"))
        names[g] = f.name.split(".R1000")[0]
    return names


class Model:
    def __init__(self, wl_lo, wl_hi, nlayer=80):
        self.names = species()
        self.p = np.logspace(-8, 1, nlayer)
        self.rt = Radtrans(pressures=self.p, line_species=list(self.names.values()), rayleigh_species=["H2", "He"],
                           gas_continuum_contributors=CIA, wavelength_boundaries=[wl_lo.min() * 0.995, wl_hi.max() * 1.005],
                           line_opacity_mode="c-k", path_input_data=WORK)
        wl = 2.99792458e10 / self.rt.frequencies * 1e4
        o = np.argsort(wl)
        w = wl[o]
        e = np.concatenate([[w[0] - (w[1] - w[0]) / 2], (w[1:] + w[:-1]) / 2, [w[-1] + (w[-1] - w[-2]) / 2]])
        ov = np.clip(np.minimum(wl_hi[:, None], e[1:]) - np.maximum(wl_lo[:, None], e[:-1]), 0, None)
        self.bin = np.zeros((len(wl_lo), len(wl)))
        self.bin[:, o] = ov / ov.sum(1, keepdims=True)
        self.mol = {g: get_species_molar_mass(n) for g, n in self.names.items()}

    def depth(self, T, vmr, log_kappa, alpha, rp, mass_g, rstar):
        """Binned depth; vmr by gas, kappa in cm^2/g at 3.5 um, rp in cm at 1 mbar."""
        one = np.ones(len(self.p))
        h2 = (1 - sum(vmr.values())) / (1 + HE_OVER_H2)
        he = h2 * HE_OVER_H2
        mmw = h2 * 2.016 + he * 4.0026 + sum(v * self.mol[g] for g, v in vmr.items())
        mf = {self.names[g]: v * self.mol[g] / mmw * one for g, v in vmr.items()}
        mf["H2"], mf["He"] = h2 * 2.016 / mmw * one, he * 4.0026 / mmw * one

        _, r, _ = self.rt.calculate_transit_radii(
            temperatures=T * one, mass_fractions=mf, mean_molar_masses=mmw * one, reference_gravity=G_NEWTON * mass_g / rp**2,
            planet_radius=rp, reference_pressure=P_REF, variable_gravity=True,
            power_law_opacity_350nm=10**log_kappa * (0.35 / WL_CLOUD) ** (-alpha), power_law_opacity_coefficient=-alpha)
        return self.bin @ (r / rstar) ** 2
