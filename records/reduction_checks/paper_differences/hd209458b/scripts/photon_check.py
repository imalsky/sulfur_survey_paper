"""Is the LCData err the Poisson limit of the flux in electrons? Prints per channel median flux, err, sqrt(flux),
err/sqrt(flux), and the measured point-to-point scatter / err. usage: photon_check.py LCDATA"""
import sys
import numpy as np, xarray as xr
d = xr.open_dataset(sys.argv[1]); f, e, m = d.data.values, d.err.values, d.mask.values
print("units:", d.data.attrs.get("flux_units", d.attrs.get("flux_units", "?")))
for ch in range(0, 25, 4):
    x = np.where(m[ch], np.nan, f[ch])[990:]; ee = np.where(m[ch], np.nan, e[ch])[990:]
    F, E = np.nanmedian(x), np.nanmedian(ee)
    p2p = np.nanstd(np.diff(x)) / np.sqrt(2)
    print(f"ch {ch:2d} flux {F:12.1f} err {E:9.1f} sqrt(flux) {np.sqrt(F):9.1f} err/sqrt {E/np.sqrt(F):.3f} p2p/err {p2p/E:.3f}")
