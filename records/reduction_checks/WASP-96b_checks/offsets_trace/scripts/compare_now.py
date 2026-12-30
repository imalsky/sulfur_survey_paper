"""Ours (current Stage5_pub) against the exoTEDRF table, the figure's exoTEDRF and the figure's Eureka!.

The first argument is the folder where the Zenodo archive is unpacked (unzip of
records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo.zip); it holds WASP-96b_Zenodo/.

usage: compare_now.py ZEN_PARENT
"""

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

P = Path(__file__).resolve().parents[5]
Z = Path(sys.argv[1]).resolve() / "WASP-96b_Zenodo" / "Transmission_Spectra"
CK = Path(__file__).resolve().parents[2]


def ours(det, stage="Stage5_pub", red=P / "data/inhouse_reductions/WASP-96b"):
    """Per-bin depth (ppm) and its error from our Stage 5 emcee fit tables, on the bins_pub bin centres."""
    edges = np.loadtxt(f"{red}/{det}/bins_pub.txt")
    rows = []
    for f in glob.glob(f"{red}/{det}/{stage}/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp = t.loc["rp", "50th"]
        rows.append((ch, rp**2 * 1e6, rp * (t.loc["rp", "84th"] - t.loc["rp", "16th"]) * 1e6))
    o = pd.DataFrame(sorted(rows), columns=["ch", "depth_ppm", "err_ppm"])
    o["wave"] = edges.mean(axis=1)
    return o


def off(a, b, tol):
    """Count, error-weighted mean and plain mean of the depth difference a - b over bins matched within tol."""
    wa, wb = a.wave.to_numpy(), b.wave.to_numpy()
    i = np.abs(wa[:, None] - wb[None, :]).argmin(1)
    ok = np.abs(wa / wb[i] - 1) < tol
    a, b = a[ok], b.iloc[i[ok]]
    s = np.hypot(a.err_ppm.to_numpy(), b.err_ppm.to_numpy())
    d = a.depth_ppm.to_numpy() - b.depth_ppm.to_numpy()
    return len(a), np.sum(d / s**2) / np.sum(1 / s**2), np.mean(d)


def table(det):
    """Read the Zenodo exoTEDRF R300 table of one detector, with columns renamed depth_ppm and err_ppm."""
    return pd.read_csv(
        f"{Z}/WASP-96b_NIRSpec_G395H_{det.upper()}_transmission_spectrum_PriorLD_Slope_R300.csv", comment="#"
    ).rename(columns={"dppm": "depth_ppm", "dppm_err": "err_ppm"})


if __name__ == "__main__":
    fig = {k: pd.read_csv(f"{CK}/published_{k}_R300_from_figure.csv") for k in ("eureka", "exotedrf")}
    for det in ("nrs1", "nrs2"):
        tab = table(det)
        o = ours(det)
        print(det, "ours bins", len(o))
        print("  ours - table          n %d wmean %+.1f mean %+.1f" % off(o, tab, 1e-4))
        for k, f in fig.items():
            print(f"  ours - fig {k:8s}  n %d wmean %+.1f mean %+.1f" % off(o, f, 1.3e-3))
        print("  table - fig exotedrf  n %d wmean %+.1f mean %+.1f" % off(tab, fig["exotedrf"], 1e-4))
        print("  fig eureka - fig exo  n %d wmean %+.1f mean %+.1f" % off(fig["eureka"], fig["exotedrf"], 1.3e-3))
