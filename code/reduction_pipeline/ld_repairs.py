"""Repairs of the limb-darkening integration Eureka! 1.4 and ExoTiC-LD 3.2.1 do at Stage 4.

`reduce.py` installs both before every Stage 4 run, after it has checked the Eureka! release. `repair_ld_bands`
gives each bin its own band; `repair_ld_integration` integrates that band whole on the model's coarse rows. The
tests, sizes and choices behind them are in notes.md "Limb darkening: model rows per band" and "Eureka! 1.4's
limb-darkening bands, repaired".
"""

import numpy as np

# A limb-darkening band must have a model row this close to its centre, in um. ExoTiC-LD takes the row nearest the
# centre of a band that holds fewer than two rows, however far away it is; the grid's intervals are 0.002 um below
# 1 um, 0.005 um to 1.6 um and 0.01 to 0.04 um beyond, up to 10.02 um, and it has no row from there to 20 um
# (notes.md "Limb darkening: model rows per band").
LD_MAX_ROW_DISTANCE_UM = 0.025
# One edge of the Kurucz intervals the grid's rows are means of, in angstroms (repair_ld_integration). Rows are
# 20 A apart from 0.365 to 1 um, so there each edge is the midpoint of two rows; the others follow, each row being its
# interval's centre. They hold from 0.364 to 10.04 um (the next row is at 20 um) and fall on 1.0, 1.455, 1.459,
# 1.465, 1.6, 3.2 and 6.4 um where the spacing changes (notes.md "Limb darkening: model rows per band").
LD_ROW_EDGE_AA = 9000.0
AA_PER_UM = 1e4  # ExoTiC-LD works in angstroms
EXOTIC_LD_VERSION_REPAIRED = "3.2.1"  # the release whose band integration was read


def repair_ld_bands() -> None:
    """Integrate each bin's limb darkening over the bin itself.

    Eureka! 1.4's `generate_LD.exotic_ld` runs a bin's band from its lower edge to the next bin's lower edge
    (generate_LD.py lines 69-74), so a bin before a gap gets the gap too and a bin that overlaps the next gets less
    than itself. Each bin is computed here as a grid of its own; on a contiguous grid the bands, and so the
    coefficients, are the shipped ones.
    """
    from eureka.S4_generate_lightcurves import generate_LD  # noqa: PLC0415  (as the other repairs: Eureka! loads late)

    shipped = generate_LD.exotic_ld
    if getattr(shipped, "own_bands", False):
        return

    def exotic_ld(meta, spec, log, white=False):
        if white:
            return shipped(meta, spec, log, white=True)
        low, high, n = meta.wave_low, meta.wave_hi, meta.nspecchan
        try:
            parts = []
            for a, b in zip(low, high, strict=True):
                meta.wave_low, meta.wave_hi, meta.nspecchan = [a], [b], 1
                parts.append(shipped(meta, spec, log))
        finally:
            meta.wave_low, meta.wave_hi, meta.nspecchan = low, high, n
        return tuple(np.concatenate(c) for c in zip(*parts, strict=True))

    exotic_ld.own_bands = True
    generate_LD.exotic_ld = exotic_ld


def repair_ld_integration() -> None:
    """Integrate a limb-darkening band over all of it.

    ExoTiC-LD 3.2.1's `_integrate_I_mu` (ld_computation.py:620-684) interpolates the throughput and the stellar model
    from their samples strictly inside the band, with zero outside them, so a band only a few samples wide loses its
    edges: a SOSS order-1 bin of 85 A at 0.85 um keeps 37 % of itself (errors_found.md, item 23). Here the band is
    integrated whole. Each model row is the mean intensity of one of Kurucz's 1221 wavelength intervals (Kostogryz et
    al. 2022, 2023), so it is held constant over its interval; the throughput Eureka! passes (for G395H and F444W
    its polynomial extension of the file, errors_found.md item 19) is interpolated linearly over its samples and is
    zero outside them, as in ExoTiC-LD (the last G395H NRS2 bin runs past the file's 5.177 um). The
    integrand is then linear between consecutive points of the union of band ends, throughput samples and interval
    edges, and the trapezoid rule on that union is exact (notes.md "Limb darkening: model rows per band").
    """
    from importlib.metadata import version  # noqa: PLC0415

    from exotic_ld import StellarLimbDarkening  # noqa: PLC0415

    if version("exotic-ld") != EXOTIC_LD_VERSION_REPAIRED:
        raise RuntimeError(
            f"ExoTiC-LD {version('exotic-ld')} is installed; the band integration repaired here is "
            f"read from {EXOTIC_LD_VERSION_REPAIRED}: run with the Eureka! env or re-check the repair"
        )
    if getattr(StellarLimbDarkening._integrate_I_mu, "whole_band", False):
        return

    def row_intervals(rows):
        """Return the edges of the intervals centred on `rows`, built outward from LD_ROW_EDGE_AA, and which hold.

        An interval holds if it and every interval between it and the anchor bracket their rows and are at most
        2 LD_MAX_ROW_DISTANCE_UM wide: an edge comes from all the rows between it and the anchor.
        """
        k = int(np.searchsorted(rows, LD_ROW_EDGE_AA))
        e = np.empty(rows.size + 1)
        e[k] = LD_ROW_EDGE_AA
        for i in range(k, rows.size):
            e[i + 1] = 2 * rows[i] - e[i]
        for i in range(k - 1, -1, -1):
            e[i] = 2 * rows[i] - e[i + 1]
        ok = (e[:-1] < rows) & (rows < e[1:]) & (np.diff(e) <= 2 * LD_MAX_ROW_DISTANCE_UM * AA_PER_UM)
        return e, np.concatenate([np.logical_and.accumulate(ok[:k][::-1])[::-1], np.logical_and.accumulate(ok[k:])])

    def integrate_i_mu(self, wavelength_range, mode, custom_wavelengths, custom_throughput):
        if mode == "custom":
            s_w, s_t = np.asarray(custom_wavelengths, float), np.asarray(custom_throughput, float)
        else:
            s_w, s_t = self._read_sensitivity_data(mode)
        m_w, m_i = self.stellar_wavelengths, self.stellar_intensities
        a, b = np.sort(np.asarray(wavelength_range, float))
        if b <= s_w[0] or s_w[-1] <= a:
            raise ValueError(f"limb-darkening band {a}-{b} A misses the throughput of {mode} ({s_w[0]}-{s_w[-1]} A)")
        if a < m_w[0] or b > m_w[-1]:
            raise ValueError(f"limb-darkening band {a}-{b} A leaves the stellar model ({m_w[0]}-{m_w[-1]} A)")
        a, b = max(a, s_w[0]), min(b, s_w[-1])  # zero throughput outside its file
        e, holds = row_intervals(m_w)
        j = np.flatnonzero((e[1:] > a) & (e[:-1] < b))  # the intervals the band touches
        if j.size == 0 or not holds[j].all():
            raise ValueError(
                f"limb-darkening band {a}-{b} A: the stellar rows from there to {LD_ROW_EDGE_AA} A are "
                f"not the centres of intervals up to {2 * LD_MAX_ROW_DISTANCE_UM} um wide built from an "
                "edge there, as MPS-ATLAS rows are; check the model (reduce.py LD_GRID)"
            )
        e_band = e[j[0] : j[-1] + 2]
        x = np.unique(np.concatenate([[a, b], s_w[(s_w > a) & (s_w < b)], e_band[1:-1]]))
        row = j[0] + np.searchsorted(e_band, 0.5 * (x[:-1] + x[1:])) - 1
        tp = np.interp(x, s_w, s_t)
        i_mu = np.sum((0.5 * (tp[:-1] + tp[1:]) * np.diff(x))[:, None] * m_i[row], axis=0)
        if not i_mu[0] > 0:
            raise ValueError(f"zero intensity at mu = 1 in the band {a}-{b} A; check that it is in angstroms")
        self.I_mu = i_mu / i_mu[0]

    integrate_i_mu.whole_band = True
    StellarLimbDarkening._integrate_I_mu = integrate_i_mu
