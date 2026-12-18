"""The first, linear version of the driver's whole-band limb-darkening integration (arm B; not adopted).

The model rows are taken as points joined linearly, not as interval means; the throughput is linear on its full
file. Their product is quadratic between consecutive points of the union of both sample sets and the band ends, so
Simpson's rule on that union is exact. Kept to compare with the adopted step version (`ld_repairs.py`).
"""

import numpy as np


def repair_ld_integration():
    """Install the linear whole-band integration in ExoTiC-LD."""
    from exotic_ld import StellarLimbDarkening

    if getattr(StellarLimbDarkening._integrate_I_mu, "whole_band", False):
        return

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
        x = np.unique(np.concatenate([[a, b], s_w[(s_w > a) & (s_w < b)], m_w[(m_w > a) & (m_w < b)]]))

        def integrand(z):
            i_z = np.column_stack([np.interp(z, m_w, m_i[:, k]) for k in range(m_i.shape[1])])
            return np.interp(z, s_w, s_t)[:, None] * i_z

        h = np.diff(x)[:, None]
        i_mu = np.sum(h / 6 * (integrand(x[:-1]) + 4 * integrand(0.5 * (x[:-1] + x[1:])) + integrand(x[1:])), axis=0)
        if not i_mu[0] > 0:
            raise ValueError(f"zero intensity at mu = 1 in the band {a}-{b} A; check that it is in angstroms")
        self.I_mu = i_mu / i_mu[0]

    integrate_i_mu.whole_band = True
    StellarLimbDarkening._integrate_I_mu = integrate_i_mu
