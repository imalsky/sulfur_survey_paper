"""Table of the 100 bar two-route comparison: certificates, NH3/HCN gaps above 1e-2 bar and below 1 bar, ppm, d ln L.

python scratch/start_dependence/s100_table.py OUT_TXT
Reads scratch/start_dependence/s100/*_{s1s2,cold,rt}.npz and, where present, *_{s1s2,cold}_cont.npz.
"""

import glob
import json
import os
import sys

import numpy as np

D = "scratch/start_dependence/s100"
FLOOR = 1e-10  # mixing ratio below which a gap cannot reach the spectrum
SP = ("NH3", "HCN", "CH4", "CO", "H2O", "CO2", "SO2", "H2S")


def mix(y):
    """Return the mixing ratios of the column y."""
    return y / y.sum(-1, keepdims=True)


def gaps(ya, yb, sidx, p):
    """Max |dex| gap above 1e-4 bar, in 1e-4 to 1e-2 bar and below 1 bar, where either column has x >= FLOOR."""
    top, up, deep = p < 1e-4, (p >= 1e-4) & (p < 1e-2), p >= 1.0
    out = {}
    for s in SP:
        xa, xb = mix(ya)[:, sidx[s]], mix(yb)[:, sidx[s]]
        d = np.abs(np.log10(np.maximum(xa, 1e-30) / np.maximum(xb, 1e-30)))
        d = np.where(np.maximum(xa, xb) >= FLOOR, d, 0.0)
        out[s] = (float(d[top].max()), float(d[up].max()), float(d[deep].max()))
    return out


def r100(wl, depth):
    """Return the depth averaged in bins of resolving power 100 from 1 to 5 um."""
    edges = 1.01 ** np.arange(int(np.log(5.0) / np.log(1.01)) + 1)
    w = np.digitize(wl, edges) - 1
    return np.array([depth[w == k].mean() if np.any(w == k) else np.nan for k in range(len(edges) - 1)])


def main():
    """Print and save the comparison table of every draw that has both routes saved."""
    lines = []
    for fa in sorted(glob.glob(f"{D}/*_s1s2.npz")):
        stem = fa.removesuffix("_s1s2.npz")
        name = os.path.basename(stem)
        fb = f"{stem}_cold.npz"
        if not os.path.exists(fb):
            continue
        a, b = np.load(fa), np.load(fb)
        sidx, p = json.loads(str(a["species"])), a["p_bar"]
        th = a["theta"]
        head = (
            f"{name:12s} lnZ {th[0]:+.2f} c_o {th[1]:+.2f} lnKzz {th[2]:+.2f} s_o {th[3]:+.2f} T {a['T'].min():.0f}-"
            f"{a['T'].max():.0f} K | s1 cert {bool(a['s1_cert'])} | s1s2 cert {bool(a['cert'])} acc {int(a['accept'])}"
            f" t {float(a['t']):.1e} | cold cert {bool(b['cert'])} acc {int(b['accept'])} t {float(b['t']):.1e}"
        )
        lines.append(head)
        g = gaps(a["y"], b["y"], sidx, p)
        lines.append(
            "   gap dex (<1e-4 / 1e-4..1e-2 / >=1 bar, x>=1e-10): "
            + " ".join(f"{s} {'/'.join(f'{v:.3f}' for v in x)}" for s, x in g.items())
        )
        frt = f"{stem}_rt.npz"
        if os.path.exists(frt):
            r = np.load(frt)
            ra, rb = r100(r["wl_um"], r["depth_s1s2"]), r100(r["wl_um"], r["depth_cold"])
            dd = (rb - ra) * 1e6
            k3 = int(np.log(3.0) / np.log(1.01))
            fc = f"{stem}_rtc.npz"
            if os.path.exists(fc):
                q = np.load(fc)
                lines.append(
                    "   misfit-free 0.5 chi2: "
                    + " ".join(f"{k[4:]} {float(q[k]):.3f}" for k in q.files if k.startswith("chi_"))
                    + "".join(f" | lnL {k[5:]} {float(q[k]):.2f}" for k in q.files if k.startswith("logl_"))
                )
            lines.append(
                f"   R100 cold-s1s2: 3.0 um {dd[k3]:+.2f} ppm, max |d| {np.nanmax(np.abs(dd)):.2f} ppm; d ln L "
                f"{float(r['logl_cold'] - r['logl_s1s2']):+.3f} (lnR0 {float(r['lnR0']):+.3f})"
            )
        for route, ref in (("s1s2", a), ("cold", b)):
            fc = f"{stem}_{route}_cont.npz"
            if os.path.exists(fc):
                c = np.load(fc)
                mv = gaps(c["y"], ref["y"], sidx, p)
                lines.append(
                    f"   {route} continued to t {float(c['t']):.1e} s (accept {int(c['accept'])}, cert at exit "
                    f"{bool(c['cert'])}): moved "
                    + " ".join(
                        f"{s} {'/'.join(f'{v:.3f}' for v in x)}"
                        for s, x in mv.items()
                        if s in ("NH3", "HCN", "CH4", "CO")
                    )
                )
        fa2, fb2 = f"{stem}_s1s2_cont.npz", f"{stem}_cold_cont.npz"
        if os.path.exists(fa2) and os.path.exists(fb2):
            g2 = gaps(np.load(fa2)["y"], np.load(fb2)["y"], sidx, p)
            lines.append(
                "   gap after both continued: "
                + " ".join(f"{s} {'/'.join(f'{v:.3f}' for v in x)}" for s, x in g2.items())
            )
    print("\n".join(lines))
    open(sys.argv[1], "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
