"""Transit depth of an atmosphere with an SO2 amount of its own, computed with petitRADTRANS.

The other gases come from the table of ``chemistry_table.py``, or each has one free amount. SO2 is added
at one mixing ratio for the whole column, as Rustamkulov et al. 2023 and Alderson et al. 2023 add it to their
equilibrium models of WASP-39b. The cloud, the opacity tables and the radius reference are those of the survey's
retrievals, and so is the temperature profile beside the table's gases.
"""

from pathlib import Path
from typing import Any

import numpy as np

DATA = Path("/home/imalsky/VULCAN_Project/.prt-data/so2_significance")
AEROSOL = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/data/aerosol")
GAS_CONSTANT = 8.314462618e7  # erg/mol/K
BAR = 1e6  # dyn/cm^2
P_TOP_BAR, P_BOTTOM_BAR = 1e-8, 10.0
N_LAYERS = 80  # the binned depths are within 5 ppm of 160 layers
P_REF_BAR = 1e-3  # the pressure of the reference radius
WL_CLOUD_UM = 3.5  # where the cloud opacity is quoted
WL_PRT_CLOUD_UM = 0.35  # where petitRADTRANS wants it
REDISTRIBUTION = 0.25  # Guillot's f, irradiation spread over the whole planet
T_RANGE_K = (220.0, 2980.0)  # the survey's limits for the opacity tables
SO2_MOLAR_MASS = 64.06  # g/mol
H2_OF_H2_HE = 0.8547  # solar, by number


def guillot_temperature(
    p_bar: np.ndarray, t_irr: float, t_int: float, log_kappa: float, log_gamma: float, gravity: float
) -> np.ndarray:
    """Return the temperature profile of Guillot (2010) Eq. 29, K, at the pressures ``p_bar``."""
    gamma = 10.0**log_gamma
    tau = p_bar * BAR * 10.0**log_kappa / gravity
    root3 = np.sqrt(3.0)
    irradiated = 2 / 3 + 1 / (gamma * root3) + (gamma / root3 - 1 / (gamma * root3)) * np.exp(-gamma * tau * root3)
    return (0.75 * t_int**4 * (2 / 3 + tau) + 0.75 * t_irr**4 * REDISTRIBUTION * irradiated) ** 0.25


class ChemistryTable:
    """Equilibrium mixing ratios on fixed pressures, interpolated in log metallicity, C/O and temperature."""

    def __init__(self, path: Path, p_bar: np.ndarray) -> None:
        with np.load(path) as d:
            self.names = d["names"].tolist()
            self.log_z, self.c_to_o, self.t = d["log10_z"], d["c_to_o"], d["t_k"]
            values = np.concatenate([d["log10_x"], np.log10(d["mmw"])[..., None]], axis=-1)
            log_p = d["log10_p_bar"]
        j, f = _cell(log_p, np.log10(p_bar))
        self.values = (1 - f[:, None]) * values[:, :, :, j] + f[:, None] * values[:, :, :, j + 1]
        self.layer = np.arange(p_bar.size)

    def __call__(
        self, log_z: float, c_to_o: float, temperature: np.ndarray
    ) -> tuple[dict[str, np.ndarray], np.ndarray]:
        """Return the mixing ratios by gas and the mean molar mass (g/mol), each on the layers."""
        i, fi = _cell(self.log_z, log_z)
        j, fj = _cell(self.c_to_o, c_to_o)
        k, fk = _cell(self.t, temperature)
        v = self.values
        near = (1 - fi) * ((1 - fj) * v[i, j] + fj * v[i, j + 1]) + fi * ((1 - fj) * v[i + 1, j] + fj * v[i + 1, j + 1])
        x = 10.0 ** ((1 - fk[:, None]) * near[k, self.layer] + fk[:, None] * near[k + 1, self.layer])
        return dict(zip(self.names, x.T, strict=False)), x[:, -1]


def _cell(nodes: np.ndarray, x: float | np.ndarray) -> tuple[Any, Any]:
    """Return the index of the table cell that holds ``x`` and the fraction of the way across it."""
    if np.min(x) < nodes[0] or np.max(x) > nodes[-1]:
        raise ValueError(f"{np.min(x):.3g} to {np.max(x):.3g} is outside the table's {nodes[0]:.3g} to {nodes[-1]:.3g}")
    i = np.clip(np.searchsorted(nodes, x, side="right") - 1, 0, len(nodes) - 2)
    return i, (x - nodes[i]) / (nodes[i + 1] - nodes[i])


class TransitModel:
    """Binned transit depths on the bins ``wl_lo`` to ``wl_hi``, um, with a condensate's opacity if one is named."""

    def __init__(
        self, wl_lo: np.ndarray, wl_hi: np.ndarray, mie_species: str | None = None, n_layers: int = N_LAYERS
    ) -> None:
        # The tests run without petitRADTRANS.
        from petitRADTRANS.chemistry.utils import get_species_molar_mass  # noqa: PLC0415 (see above)
        from petitRADTRANS.radtrans import Radtrans  # noqa: PLC0415 (see above)

        self.p_bar = np.geomspace(P_TOP_BAR, P_BOTTOM_BAR, n_layers)
        self.chemistry = ChemistryTable(DATA / "chemistry_table.npz", self.p_bar)
        self.gases = [g for g in self.chemistry.names if g not in {"H2", "He"}] + ["SO2"]
        root = DATA / "opacity_input"
        files = {g: next((root / "opacities/lines/correlated_k" / g).glob("*/*.h5")) for g in self.gases}
        self.species = {g: f.name.split(".R1000")[0] for g, f in files.items()}
        self.molar_mass = {g: get_species_molar_mass(s) for g, s in self.species.items()} | {"H2": 2.016, "He": 4.0026}
        self.rt = Radtrans(
            pressures=self.p_bar,
            line_species=list(self.species.values()),
            rayleigh_species=["H2", "He"],
            gas_continuum_contributors=["H2--H2", "H2--He"],
            wavelength_boundaries=[wl_lo.min() * 0.995, wl_hi.max() * 1.005],
            line_opacity_mode="c-k",
            path_input_data=str(root),
        )
        wl = 2.99792458e14 / self.rt.frequencies  # um
        self.bin_weights = _bin_weights(wl, wl_lo, wl_hi)
        if mie_species:
            with np.load(AEROSOL / f"{mie_species}.npz") as d:
                log_kappa = np.log(d["kappa"])
                self.mie_log_r = d["log10_r_um"]
                self.mie_log_kappa = np.array([np.interp(wl, d["wl_um"], row) for row in log_kappa])

    def depth(
        self,
        atmosphere: tuple[np.ndarray, dict[str, np.ndarray], np.ndarray],
        radius: float,
        gravity: float,
        r_star: float,
        cloud: tuple[float, float],
        mie: tuple[float, float] | None = None,
    ) -> np.ndarray | None:
        """Return the binned depths.

        Parameters
        ----------
        atmosphere : tuple
            Temperature (K), mixing ratios by gas and mean molar mass (g/mol), each on the layers.
        radius : float
            Radius at 1 mbar, cm.
        gravity : float
            Gravity at that radius, cm/s^2.
        r_star : float
            Stellar radius, cm.
        cloud : tuple of float
            log10 of the cloud opacity at 3.5 um, cm^2/g, and its slope: opacity goes as wavelength to the minus slope.
        mie : tuple of float, optional
            log10 of the condensate's mass fraction and of its median radius, um.

        Returns
        -------
        numpy.ndarray [n_bin] or None
            Transit depth; None if the atmosphere is not bound to the planet at the top pressure.
        """
        temperature, vmr, mmw = atmosphere
        above = self.p_bar <= P_REF_BAR
        potential = GAS_CONSTANT * np.trapezoid((temperature / mmw)[above], np.log(self.p_bar[above]))
        if potential >= gravity * radius:  # petitRADTRANS would replace the negative radii and go on
            return None
        mass_fractions = {self.species.get(g, g): x * self.molar_mass[g] / mmw for g, x in vmr.items()}
        log_kappa, slope = cloud
        extra = None
        if mie is not None:
            kappa = 10.0 ** mie[0] * self._mie_opacity(mie[1])

            def extra(_: np.ndarray, p: np.ndarray) -> np.ndarray:
                return np.repeat(kappa[:, None], p.size, axis=1)

        _, transit_radius, _ = self.rt.calculate_transit_radii(
            temperatures=temperature,
            mass_fractions=mass_fractions,
            mean_molar_masses=mmw,
            reference_gravity=gravity,
            planet_radius=radius,
            reference_pressure=P_REF_BAR,
            variable_gravity=True,
            power_law_opacity_350nm=10.0**log_kappa * (WL_PRT_CLOUD_UM / WL_CLOUD_UM) ** -slope,
            power_law_opacity_coefficient=-slope,
            additional_absorption_opacities_function=extra,
        )
        return self.bin_weights @ (transit_radius / r_star) ** 2

    def atmosphere(
        self, log_z: float, c_to_o: float, temperature: np.ndarray, so2: float
    ) -> tuple[np.ndarray, dict[str, np.ndarray], np.ndarray]:
        """Return the ``atmosphere`` argument of ``depth``; ``so2`` is its mixing ratio, 0 to leave it out."""
        vmr, mmw = self.chemistry(log_z, c_to_o, temperature)
        vmr = {g: x * (1 - so2) for g, x in vmr.items()} | {"SO2": np.full(mmw.size, so2)}
        return temperature, vmr, mmw * (1 - so2) + SO2_MOLAR_MASS * so2

    def free_atmosphere(
        self, vmr: dict[str, float], temperature: float
    ) -> tuple[np.ndarray, dict[str, np.ndarray], np.ndarray] | None:
        """Return the ``atmosphere`` argument of ``depth`` for one mixing ratio a gas and one temperature, K.

        H2 and He fill the rest. None if the gases add up to more than the whole.
        """
        rest = 1 - sum(vmr.values())
        if rest <= 0:
            return None
        filled = dict.fromkeys(self.gases, 0.0) | vmr | {"H2": H2_OF_H2_HE * rest, "He": (1 - H2_OF_H2_HE) * rest}
        mmw = sum(x * self.molar_mass[g] for g, x in filled.items())
        layers = np.ones(self.p_bar.size)
        return temperature * layers, {g: x * layers for g, x in filled.items()}, mmw * layers

    def _mie_opacity(self, log_r: float) -> np.ndarray:
        """Return the condensate's opacity on the model's wavelengths, cm^2 per gram of condensate."""
        i, f = _cell(self.mie_log_r, log_r)
        return np.exp((1 - f) * self.mie_log_kappa[i] + f * self.mie_log_kappa[i + 1])


def _bin_weights(wl: np.ndarray, wl_lo: np.ndarray, wl_hi: np.ndarray) -> np.ndarray:
    """Return the matrix that averages a spectrum at ``wl`` over each bin, by the overlap of the bands with the bin."""
    order = np.argsort(wl)
    w = wl[order]
    middle = (w[1:] + w[:-1]) / 2
    edges = np.concatenate([[2 * w[0] - middle[0]], middle, [2 * w[-1] - middle[-1]]])
    overlap = np.minimum(wl_hi[:, None], edges[1:]) - np.maximum(wl_lo[:, None], edges[:-1])
    overlap = np.clip(overlap, 0, None)
    weights = np.zeros_like(overlap)
    weights[:, order] = overlap / overlap.sum(axis=1, keepdims=True)
    return weights
