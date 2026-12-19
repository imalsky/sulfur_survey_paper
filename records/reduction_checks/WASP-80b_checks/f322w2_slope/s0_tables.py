"""Step 0: the reference against their record, bins, and the published tables against each other and ours.

Eureka! table (pass-bar reference, Zenodo 25105532) and Pegasus table (paper's fiducial, Zenodo 24953069). All four
pass-bar statistics, on our production emcee depths and errors. Writes logs/s0_tables.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402

eur = np.loadtxt(F.EUREKA_DAT)
pw, phw, pd_, pe = F.pegasus()
z, d_ref, e_ref = F.reference()
ours = F.production()
wave = ours["wave"].to_numpy()

print("Eureka rows", len(eur), "Pegasus rows", len(pw), "reference rows", len(z), "our bins", len(ours))
print("reference depth - Eureka .dat depth: max |d| %.3g ppm" % np.max(np.abs(d_ref - eur[:, 2] * 1e6)))
print("reference error - Eureka .dat error: max |d| %.3g ppm" % np.max(np.abs(e_ref - eur[:, 3] * 1e6)))
print("our bin edges - reference edges: max %.2g um" % max(np.max(np.abs(ours.wave_low - z.wave_low)),
                                                           np.max(np.abs(ours.wave_hig - z.wave_hig))))
print("Pegasus centres - reference centres: max %.2g um; half widths %s" % (np.max(np.abs(pw - z.wave)),
                                                                            np.unique(phw)))
print("their S4 bins: nspecchan 100 over 2.45-3.95 um -> width %.4f um" % ((3.95 - 2.45) / 100))
assert np.allclose(pw, wave, atol=1e-5) and np.allclose(z.wave, wave, atol=1e-5)

d_e, e_e = eur[:, 2] * 1e6, eur[:, 3] * 1e6
d_o, e_o = ours["d"].to_numpy(), ours["e"].to_numpy()
rows = []
for name, a, ea, b, eb in (("ours-Eureka (the bar)", d_o, e_o, d_e, e_e), ("ours-Pegasus (fiducial)", d_o, e_o, pd_, pe),
                           ("Eureka-Pegasus", d_e, e_e, pd_, pe)):
    s = F.bar_slope(wave, a, ea, b, eb)
    rows.append({"pair": name, **{k: round(float(v), 4) for k, v in s.items()}})
    print(name, rows[-1])
pd.DataFrame(rows).to_csv(Path(__file__).resolve().parent / "logs" / "s0_tables.csv", index=False)

w = 1 / e_e**2
print("weighted mean depth: Eureka %.0f, Pegasus %.0f, ours %.0f ppm; Table 1 F322W2 white Rp/R* 0.17201 -> %.0f" % (
    np.sum(w * d_e) / np.sum(w), np.average(pd_, weights=1 / pe**2), np.average(d_o, weights=1 / e_o**2),
    0.17201**2 * 1e6))
print("median errors: ours %.1f, Eureka %.1f, Pegasus %.1f ppm" % (np.median(e_o), np.median(e_e), np.median(pe)))
print("median scatter_mult ours %.3f" % ours.scatter_mult.median())
# Block residuals of ours - Eureka after the bar's offset (0.15 um blocks)
sig = np.hypot(e_o, e_e)
off = np.sum((d_o - d_e) / sig**2) / np.sum(1 / sig**2)
diff = d_o - off - d_e
for lo in np.arange(2.45, 3.95, 0.15):
    m = (wave >= lo) & (wave < lo + 0.15)
    print("block %.2f-%.2f um: mean ours-Eureka %+.1f ppm (n %d)" % (lo, lo + 0.15, np.average(diff[m], weights=1 / sig[m] ** 2),
                                                                    m.sum()))
