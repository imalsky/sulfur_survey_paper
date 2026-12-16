"""WASP-96b G395H: this reduction against both published reductions of the same visit.

The published paper (arXiv 2604.05049) reduced the visit twice, with exoTEDRF and with Eureka!. Its
Zenodo record 17065171 holds the exoTEDRF spectra as tables, and both R = 300 spectra only as the
vector figure Spectra_Comparisons/NIRSpec_Compare_R300.pdf. This script recovers both from that
figure (run `pdftocairo -svg` on it first), checks the recovered exoTEDRF points against the
table, and applies the pass-bar statistics of driver/compare.py bin for bin.

usage: published_reductions.py FIGURE.svg ZENODO_SPECTRA_DIR REDUCTION_DIR OUT_DIR
"""

import glob
import re
import sys

import numpy as np
import pandas as pd

X_TICKS = ((93.675811, 3.0), (521.082462, 5.0))  # figure x of the 3 and 5 um ticks
DEPTH_TICKS = ((271.652827, 12500.0), (413.403034, 15500.0))  # spectrum panel, ppm
RED = {"eureka": 98.03772, "exotedrf": 25.489807}  # red channel of each reduction's colour, percent
SAME_BIN = 1e-4  # relative difference of two centres of one bin
# The figure's Eureka! NRS2 centres sit 0.089 % below the exoTEDRF ones (a quarter of an R = 300 bin), so
# those bins overlap ours by three quarters: their depth comparison is approximate, their errors are not.
SHIFTED_BIN = 1.3e-3


def scale(v, ticks):
    """Convert figure coordinates to data values by the line through two tick marks."""
    (a, fa), (b, fb) = ticks
    return fa + (v - a) / (b - a) * (fb - fa)


def read_figure(svg: str) -> dict:
    """Per reduction: wavelength (um), depth and error (ppm) of each error bar of the spectrum panel."""
    bars = {k: [] for k in RED}
    for red, xa, ya, xb, yb in re.findall(
        r'<path style="[^"]*stroke:rgb\(([\d.]+)%[^"]*" d="M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+) "', open(svg).read()
    ):
        name = next((k for k, v in RED.items() if abs(float(red) - v) < 0.01), None)
        if name is None or xa != xb or ya == yb:
            continue
        lo, hi = sorted(scale(np.array([float(ya), float(yb)]), DEPTH_TICKS))
        bars[name].append((scale(float(xa), X_TICKS), 0.5 * (lo + hi), 0.5 * (hi - lo)))
    out = {k: pd.DataFrame(sorted(v), columns=["wave", "depth_ppm", "err_ppm"]).round(4) for k, v in bars.items()}
    # The legend draws one handle per reduction, with one depth and length: it is the only bar both sets share.
    key = ["depth_ppm", "err_ppm"]
    shared = out["eureka"].merge(out["exotedrf"], on=key)[key].drop_duplicates()
    if len(shared) != 1:
        raise ValueError(f"expected one legend handle in both sets, found {len(shared)}")
    for k, t in out.items():
        legend = (t[key] == shared.iloc[0]).all(axis=1)
        out[k] = t[np.logical_not(legend)].reset_index(drop=True)
        print(f"{k}: {len(t)} bars in the figure, {len(out[k])} data points, 1 legend handle")
    return out


def bar(wave, d_a, e_a, d_b, e_b) -> str:
    """The pass-bar statistics of a against b, one constant offset removed."""
    sigma = np.hypot(e_a, e_b)
    offset = np.sum((d_a - d_b) / sigma**2) / np.sum(1 / sigma**2)
    resid = (d_a - offset - d_b) / sigma
    return (
        f"n {len(wave)}, offset {offset:+.0f} ppm, median |resid| {np.median(np.abs(resid)):.2f} sigma, "
        f"beyond 2 sigma {np.mean(np.abs(resid) > 2):.3f}, error ratio {np.median(e_a / e_b):.2f}"
    )


def ours_on_published_bins(reduction: str, det: str) -> pd.DataFrame:
    """Read this reduction's fitted depth and error (ppm) per published bin of one detector."""
    edges = np.atleast_2d(np.loadtxt(f"{reduction}/{det}/bins_pub.txt"))
    rows = []
    for f in glob.glob(f"{reduction}/{det}/Stage5_pub/chunk*/S5_*/*/S5_emcee_fitparams_ch*.csv"):
        t = pd.read_csv(f).set_index("Parameter")
        ch = int(f.rsplit("_ch", 1)[1].split(".")[0])
        rp = t.loc["rp", "50th"]
        rows.append((ch, rp**2 * 1e6, rp * (t.loc["rp", "84th"] - t.loc["rp", "16th"]) * 1e6))
    out = pd.DataFrame(sorted(rows), columns=["ch", "depth_ppm", "err_ppm"])
    if not np.array_equal(out["ch"], np.arange(len(edges))):
        raise ValueError(f"{det}: fitted channels do not match {len(edges)} bins")
    out["wave"] = edges.mean(axis=1)
    return out


def matched(a: pd.DataFrame, b: pd.DataFrame, tol: float = SAME_BIN):
    """Rows of a and b whose centre wavelengths agree to the relative tolerance."""
    wa, wb = a["wave"].to_numpy(), b["wave"].to_numpy()
    i = np.abs(wa[:, None] - wb[None, :]).argmin(axis=1)
    ok = np.abs(wa / wb[i] - 1) < tol
    return a[ok].reset_index(drop=True), b.iloc[i[ok]].reset_index(drop=True)


def main() -> None:
    """Recover the published spectra from the figure, write them, and print the bin-for-bin comparisons."""
    svg, zenodo, reduction, out_dir = sys.argv[1:5]
    fig = read_figure(svg)
    for name, t in fig.items():
        t.to_csv(f"{out_dir}/published_{name}_R300_from_figure.csv", index=False, float_format="%.4f")
    for det in ("nrs1", "nrs2"):
        table = pd.read_csv(
            f"{zenodo}/WASP-96b_NIRSpec_G395H_{det.upper()}_transmission_spectrum_PriorLD_Slope_R300.csv", comment="#"
        ).rename(columns={"dppm": "depth_ppm", "dppm_err": "err_ppm"})
        lo, hi = table["wave"].min() - 0.01, table["wave"].max() + 0.01
        print(f"\n{det.upper()}")
        t = fig["exotedrf"][(fig["exotedrf"]["wave"] > lo) & (fig["exotedrf"]["wave"] < hi)]
        a, b = matched(table, t)
        d = a["depth_ppm"] - b["depth_ppm"]
        print(
            f"  exoTEDRF table against the figure's exoTEDRF: {len(a)} of {len(table)} table bins and "
            f"{len(t)} figure points share a centre; depth difference mean {d.mean():+.1f}, "
            f"rms about it {d.std():.1f} ppm; error ratio {np.median(a['err_ppm'] / b['err_ppm']):.3f}"
        )
        ours = ours_on_published_bins(reduction, det)
        a, b = matched(ours, table)
        print(
            "  ours against the exoTEDRF table:        "
            f"{bar(a['wave'], a['depth_ppm'], a['err_ppm'], b['depth_ppm'], b['err_ppm'])}"
        )
        for name, t in fig.items():
            a, b = matched(ours, t, SHIFTED_BIN)
            print(
                f"  ours against the figure's {name:8s}:    "
                f"{bar(a['wave'], a['depth_ppm'], a['err_ppm'], b['depth_ppm'], b['err_ppm'])}"
            )
        e, x = (t[(t["wave"] > lo) & (t["wave"] < hi)] for t in (fig["eureka"], fig["exotedrf"]))
        a, b = matched(e, x, SHIFTED_BIN)
        print(
            "  figure's Eureka! against its exoTEDRF:  "
            f"{bar(a['wave'], a['depth_ppm'], a['err_ppm'], b['depth_ppm'], b['err_ppm'])}"
        )


if __name__ == "__main__":
    main()
