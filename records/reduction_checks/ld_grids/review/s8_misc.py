"""Cadence independence of the bias, and sensitivity of the fixed coefficients to ExoTiC-LD's mu_min (survey 0.1)."""

import numpy as np
import rv

edges = rv.r100_edges(2.45, 3.95)[::4]
for pname, vis, sn, mn in (
    ("WASP-80 b", (1185, 2), (0.0, 4500, 4.5), (-0.15, 4100, 4.7)),
    ("HD 209458 b", (1274, 2), (0.0, 6000, 4.5), (0.0, 6100, 4.5)),
):
    st = rv.star(pname)
    w = rv.window_visits(pname, *vis)
    ss, sm = rv.sld("stagger", *sn), rv.sld("mps1", *mn)
    us = np.array([rv.quad(ss, a, b, "JWST_NIRCam_F322W2") for a, b in zip(edges[:-1], edges[1:])])
    um = np.array([rv.quad(sm, a, b, "JWST_NIRCam_F322W2") for a, b in zip(edges[:-1], edges[1:])])
    for cad in (30.0, 10.0, 120.0):
        f = rv.Fit(st, w, cadence_s=cad)
        b = np.array([f.bias(s_, m_) for s_, m_ in zip(us, um)])
        print(
            f"{pname} F322W2 (12 wide bins) mps1 vs stagger, cadence {cad:5.0f} s: "
            f"mean {b.mean():+.2f} tilt {b[-1] - b[0]:+.2f}"
        )
    f = rv.Fit(st, w)
    for name, s, u in (("mps1", sm, um), ("stagger", ss, us)):
        u2 = np.array([rv.quad(s, a, b, "JWST_NIRCam_F322W2", mu_min=0.2) for a, b in zip(edges[:-1], edges[1:])])
        b = np.array([f.bias(a_, b_) for a_, b_ in zip(u, u2)])
        print(
            f"  {name}: coefficients with mu_min 0.2 against mu_min 0.1: "
            f"mean {b.mean():+.1f} tilt {b[-1] - b[0]:+.1f} max {b[np.argmax(abs(b))]:+.1f} ppm"
        )
