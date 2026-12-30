"""Item 3: wavelength coverage and sampling of the MPS-ATLAS and Stagger files, and ExoTiC-LD's behaviour at edges."""

import numpy as np
import pandas as pd
import rv

# 1. range and row count of every grid file on disk (first column only)
for grid in ("mps1", "mps2", "kurucz", "stagger"):
    files = sorted((rv.DATA / grid).rglob("*_spectra.dat"))
    lo, hi, n, nmu, bad = [], [], [], [], 0
    for f in files:
        w = np.loadtxt(f, skiprows=2, usecols=0)
        mus = np.loadtxt(f, skiprows=1, max_rows=1)
        lo.append(w[0])
        hi.append(w[-1])
        n.append(len(w))
        nmu.append(len(mus))
        bad += int(np.any(np.diff(w) <= 0))
    print(
        f"{grid}: {len(files)} files; first wl {min(lo) / 1e4:.4f}-{max(lo) / 1e4:.4f} um; "
        f"last wl {min(hi) / 1e4:.3f}-{max(hi) / 1e4:.3f} um; rows {min(n)}-{max(n)}; "
        f"mu points {set(nmu)}; files with non-increasing wl {bad}"
    )

wm, mus_m, im = rv.read_node("mps1", -0.15, 4100, 4.7)
ws, mus_s, is_ = rv.read_node("stagger", 0.0, 4500, 4.5)
print("MPS mu >= 0.1:", mus_m[mus_m >= 0.1], " Stagger mu >= 0.1:", np.round(mus_s[mus_s >= 0.0999], 3))
print("\nwavelength step of the model files (um):")
for x in (0.63, 0.85, 1.5, 2.8, 3.5, 4.5, 5.2, 7.5, 10.0, 12.0):
    km, ks = np.argmin(abs(wm - x * 1e4)), np.argmin(abs(ws - x * 1e4))
    print(
        f"  at {x:5.2f} um: MPS step {np.diff(wm)[km - 1] / 1e4:.4f}, R=100 bin width {x / 100:.4f} "
        f"-> {x / 100 / (np.diff(wm)[km - 1] / 1e4):.1f} MPS rows per bin; "
        f"Stagger step {np.diff(ws)[ks - 1] / 1e4:.6f}"
    )
# zero / negative intensities inside 0.6-12 um
for name, w, i in (("mps1 4100", wm, im), ("stagger 4500", ws, is_)):
    k = (w > 6000) & (w < 120000)
    print(
        f"{name}: rows in 0.6-12 um {k.sum()}; nonpositive I(mu=1) rows {np.sum(i[k, 0] <= 0)}; "
        f"nonfinite {np.sum(~np.isfinite(i[k]))}; any mu col nonpositive {np.sum(i[k] <= 0)}"
    )

# 2. rows per bin in each mode
MODES = {
    "SOSS2 0.63-0.85": rv.r100_edges(0.63, 0.85),
    "SOSS1 0.85-2.81": rv.r100_edges(0.85, 2.81),
    "PRISM 0.6-5.3": rv.r100_edges(0.6, 5.3),
    "F322W2 2.45-3.95": rv.r100_edges(2.45, 3.95),
    "F444W 3.89-5.045": rv.r100_edges(3.89, 5.045),
    "G395 2.76-5.17": rv.r100_edges(2.76, 5.17),
    "MIRI 5-12 (0.25 um)": np.arange(5.0, 12.0 + 1e-9, 0.25),
}
for det in ("NRS1", "NRS2"):
    d = pd.read_csv(rv.PAPER / f"records/published_spectra/pass_bar_references/HAT-P-26b/G395H_{det}.csv")
    MODES[f"HAT-P-26b pub {det} (R~400)"] = np.append(d.wave_low.to_numpy(), d.wave_hig.to_numpy()[-1])
d = pd.read_csv(rv.PAPER / "records/published_spectra/pass_bar_references/WASP-166b/G395M_0p018um.csv")
MODES["WASP-166b pub G395M 0.018 um"] = np.append(d.wave_low.to_numpy(), d.wave_hig.to_numpy()[-1])
print("\nmodel rows strictly inside a bin (ExoTiC-LD uses one nearest row as a constant when fewer than 2):")
for k, e in MODES.items():
    cm = np.array([np.sum((wm > a * 1e4) & (wm < b * 1e4)) for a, b in zip(e[:-1], e[1:])])
    cs = np.array([np.sum((ws > a * 1e4) & (ws < b * 1e4)) for a, b in zip(e[:-1], e[1:])])
    # fraction of each bin's width between its first and last interior MPS row (the part actually integrated)
    fr = []
    for a, b in zip(e[:-1], e[1:]):
        inside = wm[(wm > a * 1e4) & (wm < b * 1e4)]
        fr.append((inside[-1] - inside[0]) / ((b - a) * 1e4) if len(inside) >= 2 else np.nan)
    fr = np.array(fr)
    print(
        f"  {k:30s} {len(e) - 1:4d} bins; MPS rows/bin min {cm.min()} median {np.median(cm):.0f} max {cm.max()}; "
        f"bins with 0 rows {np.sum(cm == 0)}, 1 row {np.sum(cm == 1)}; "
        f"integrated fraction of bin (>=2 rows) "
        f"median {np.nanmedian(fr) if np.any(np.isfinite(fr)) else float('nan'):.2f} "
        f"min {np.nanmin(fr) if np.any(np.isfinite(fr)) else float('nan'):.2f}; "
        f"Stagger rows/bin min {cs.min()}"
    )

# 3. edge behaviour, run through ExoTiC-LD itself
print("\nedge runs (ExoTiC-LD 3.2.1):")
sm = rv.sld("mps1", -0.15, 4100, 4.7)
ss = rv.sld("stagger", 0.0, 4500, 4.5)


def run(tag, s, lo, hi, mode, **k):
    """Print the quadratic coefficients of one bin, or the error ExoTiC-LD raises for it."""
    try:
        u = rv.quad(s, lo, hi, mode, **k)
        print(f"  {tag}: {lo}-{hi} um {mode}: u1 {u[0]:+.4f} u2 {u[1]:+.4f}")
    except Exception as e:  # noqa: BLE001
        print(f"  {tag}: {lo}-{hi} um {mode}: {type(e).__name__}: {str(e)[:150]}")


for tag, s in (("mps1", sm), ("stagger", ss)):
    run(tag + " MIRI last bin to 12", s, 11.75, 12.0, "JWST_MIRI_LRS")
    run(tag + " MIRI inside", s, 9.75, 10.0, "JWST_MIRI_LRS")
    run(tag + " MIRI straddles throughput end 13.863", s, 13.75, 14.0, "JWST_MIRI_LRS")
    run(tag + " MIRI wholly beyond throughput", s, 14.0, 14.25, "JWST_MIRI_LRS")
    run(tag + " MIRI straddles blue throughput edge 5.0", s, 4.9, 5.1, "JWST_MIRI_LRS")
    run(tag + " MIRI 5.0-5.1 for comparison", s, 5.0, 5.1, "JWST_MIRI_LRS")
    run(tag + " SOSS2 first bin from 0.63", s, 0.63, 0.6363, "JWST_NIRISS_SOSSo2")
    run(tag + " SOSS2 straddles blue edge", s, 0.625, 0.635, "JWST_NIRISS_SOSSo2")
    run(tag + " SOSS2 wholly below 0.63", s, 0.60, 0.629, "JWST_NIRISS_SOSSo2")
    run(tag + " SOSS1 last bin to 2.81", s, 2.782, 2.81, "JWST_NIRISS_SOSSo1")
    run(tag + " PRISM first bin 0.6-0.606", s, 0.6, 0.606, "JWST_NIRSpec_prism")
    run(tag + " PRISM last bin to 5.3", s, 5.247, 5.3, "JWST_NIRSpec_prism")
    run(tag + " G395M below throughput start 2.87 (no Eureka extension)", s, 2.84, 2.868, "JWST_NIRSpec_G395M")
    run(tag + " G395M straddles 2.87", s, 2.85, 2.89, "JWST_NIRSpec_G395M")
    run(tag + " G395M 2.87-2.90", s, 2.87, 2.90, "JWST_NIRSpec_G395M")
    run(tag + " F444W beyond file end 4.998 (no extension)", s, 5.0, 5.045, "JWST_NIRCam_F444")
    flat_w = np.linspace(1.0e4, 30.0e4, 3000)
    flat_t = np.ones_like(flat_w)
    run(tag + " flat custom throughput 19.5-20.5 (Stagger ends 19.996)", s, 19.5, 20.5, "custom", cw=flat_w, ct=flat_t)
    run(tag + " flat custom throughput 19.5-19.99", s, 19.5, 19.99, "custom", cw=flat_w, ct=flat_t)
    run(tag + " flat custom throughput 20.5-21", s, 20.5, 21.0, "custom", cw=flat_w, ct=flat_t)
    # a narrow bin: 0, 1 or 2 MPS rows
    run(tag + " narrow bin 4.003-4.008 (0 MPS rows)", s, 4.003, 4.008, "JWST_NIRSpec_G395H")
    run(tag + " narrow bin 4.003-4.018 (1 MPS row?)", s, 4.003, 4.018, "JWST_NIRSpec_G395H")
    run(tag + " bin 4.003-4.043", s, 4.003, 4.043, "JWST_NIRSpec_G395H")
print("MPS rows near 4.0 um:", wm[(wm > 39800) & (wm < 40500)] / 1e4)
