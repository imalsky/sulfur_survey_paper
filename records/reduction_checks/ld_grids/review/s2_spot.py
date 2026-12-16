"""Items 1-2: spot checks against bias.csv, and two blind spots of the measure (mu sampling; law truncation)."""

import numpy as np
import pandas as pd
import rv

BIAS = pd.read_csv(rv.PAPER / "scratch/ld_grids/bias.csv")
STAG_MU = np.array([1.0, 0.9, 0.8, 0.7, 0.5, 0.3, 0.2, 0.1])


def g395h_throughput():
    """Eureka! 1.4 generate_LD.py:132-152 re-derived: blue extension of the G395H throughput."""
    d = np.loadtxt(rv.DATA / "Sensitivity_files/JWST_NIRSpec_G395H_throughput.csv", skiprows=1, delimiter=",")
    w, t = d[:, 0], d[:, 1]
    use = (w > 32000) | (w < 30000)
    poly = np.polyfit(w[use], t[use], 7)
    wp = np.linspace(2.733e4, w[0], 10000)
    tp = np.polyval(poly, wp) - 0.015
    tp[tp < 0] = 0
    return np.append(wp, w), np.append(tp, t)


def band(s, edges, mode, cw=None, ct=None):
    """Quadratic coefficients of every bin between consecutive edges."""
    return np.array([rv.quad(s, a, b, mode, cw=cw, ct=ct) for a, b in zip(edges[:-1], edges[1:])])


def nl4(s, edges, mode, cw=None, ct=None, mu_min=0.0):
    """Four-parameter non-linear coefficients of every bin between consecutive edges."""
    return np.array(
        [
            s.compute_4_parameter_non_linear_ld_coeffs([a * 1e4, b * 1e4], mode, cw, ct, mu_min=mu_min)
            for a, b in zip(edges[:-1], edges[1:])
        ]
    )


def summ(fit, u_fit, u_true, law="quadratic"):
    """Depth bias of each bin for fitted coefficients against the true ones."""
    b = np.array([fit.bias(t, f, law) for t, f in zip(u_true, u_fit)])
    return b


def show(tag, b, planet=None, mode=None, test=None, truth=None):
    """Print the mean, tilt and maximum of a bias array, with the study table row if one is named."""
    s = f"  {tag:46s} mean {b.mean():+7.1f} tilt {b[-1] - b[0]:+7.1f} max {b[np.argmax(abs(b))]:+7.1f}"
    if planet:
        r = BIAS[(BIAS.planet == planet) & (BIAS["mode"] == mode) & (BIAS.test == test) & (BIAS.truth == truth)].iloc[0]
        s += f"   | study {r.mean_bias_ppm:+7.1f} {r.tilt_ppm:+7.1f} {r.max_bin_bias_ppm:+7.1f}"
    print(s, flush=True)


def case(planet, pname, mode_key, exomode, seglist, win, stag_node, mps_node, cw=None, ct=None):
    """Print the spot checks and the two blind-spot checks for one planet and mode."""
    st = rv.star(pname)
    fit = rv.Fit(st, win)
    print(
        f"\n=== {planet} {mode_key}: star {st['teff']:.0f}/{st['logg']}/{st['mh']}, "
        f"window {win[0]:+.2f} to {win[1]:+.2f} h, {sum(len(e) - 1 for e in seglist)} bins"
    )
    star = (st["mh"], st["teff"], st["logg"])
    cat = lambda f, *a, **k: np.vstack(
        [f(*a, e, exomode, cw, ct, **k) if k else f(*a, e, exomode, cw, ct) for e in seglist]
    )
    s_ref = rv.sld("mps1", *star, "trilinear")
    s_stag = rv.sld("stagger", *stag_node)
    s_mps = rv.sld("mps1", *mps_node)
    s_mps_at = rv.sld("mps1", *stag_node)
    u_ref, u_stag, u_mps, u_at = (cat(band, s) for s in (s_ref, s_stag, s_mps, s_mps_at))
    print(
        f"  mean (u1,u2): ref {u_ref.mean(0).round(4)} stagger {u_stag.mean(0).round(4)} "
        f"mps1 nearest {u_mps.mean(0).round(4)} mps1@stagger node {u_at.mean(0).round(4)}"
    )
    show("stagger vs mps1_tri", summ(fit, u_stag, u_ref), planet, mode_key, "stagger", "mps1_tri")
    show("mps1 nearest vs mps1_tri", summ(fit, u_mps, u_ref), planet, mode_key, "mps1", "mps1_tri")
    show("mps1 nearest vs stagger", summ(fit, u_mps, u_stag), planet, mode_key, "mps1", "stagger")
    show(
        "stagger vs mps1@stagger node ('physics')",
        summ(fit, u_stag, u_at),
        planet,
        mode_key,
        "stagger",
        "mps1_at_stagger_node",
    )
    # blind spot 1: mu sampling. MPS1 at the Stagger node refitted on Stagger's 8 mu points only.
    keep = np.isin(np.round(s_mps_at.mus, 3), STAG_MU)
    assert keep.sum() == 8, keep.sum()
    s_sub = rv.custom(s_mps_at.stellar_wavelengths, s_mps_at.mus[keep], s_mps_at.stellar_intensities[:, keep])
    u_sub = cat(band, s_sub)
    show("mps1@node on Stagger's 8 mu vs own 16 mu", summ(fit, u_sub, u_at))
    show("stagger vs mps1@node, both on 8 mu", summ(fit, u_stag, u_sub))
    # blind spot 2: law truncation. Truth = the same model's 4-parameter law (all mu); fit = its fixed quadratic.
    for name, s, u in (("stagger", s_stag, u_stag), ("mps1 nearest", s_mps, u_mps)):
        c4 = cat(nl4, s)
        show(f"{name}: own quadratic vs own 4-par truth", summ(fit, u, c4, "nonlinear"))
    c4s, c4m = cat(nl4, s_stag), cat(nl4, s_mps)
    b_q = summ(fit, u_mps, u_stag)
    b_4 = summ(fit, u_mps, c4s, "nonlinear") - summ(fit, u_stag, c4s, "nonlinear")
    show("mps1 minus stagger quadratics, 4-par Stagger truth", b_4)
    return fit, u_stag, u_mps


e_f322 = [rv.r100_edges(2.45, 3.95)]
case(
    "WASP-80b",
    "WASP-80 b",
    "F322W2",
    "JWST_NIRCam_F322W2",
    e_f322,
    rv.window_visits("WASP-80 b", 1185, 2),
    (0.0, 4500, 4.5),
    (-0.15, 4100, 4.7),
)
case(
    "HD 209458b",
    "HD 209458 b",
    "F322W2",
    "JWST_NIRCam_F322W2",
    e_f322,
    rv.window_visits("HD 209458 b", 1274, 2),
    (0.0, 6000, 4.5),
    (0.0, 6100, 4.5),
)
case(
    "HAT-P-12b",
    "HAT-P-12 b",
    "SOSS2",
    "JWST_NIRISS_SOSSo2",
    [rv.r100_edges(0.63, 0.85)],
    rv.window_visits("HAT-P-12 b", 1281, 3),
    (0.0, 4500, 4.5),
    (-0.3, 4600, 4.6),
)
case(
    "WASP-39b",
    "WASP-39 b",
    "MIRI",
    "JWST_MIRI_LRS",
    [np.arange(5.0, 10.0 + 1e-9, 0.25)],
    rv.window_visits("WASP-39 b", 2783, 1),
    (0.0, 5500, 4.5),
    (0.0, 5500, 4.5),
)
# G395H HAT-P-30b: in-house R = 100 edges, manifest window, Eureka's blue throughput extension
segs = []
for det in ("NRS1", "NRS2"):
    d = pd.read_csv(rv.PAPER / f"data/inhouse_reductions/WASP-39b/spectrum/G395H_{det}_R100.csv")
    segs.append(np.append(d.wave_low.to_numpy(), d.wave_hig.to_numpy()[-1]))
m = pd.read_csv(rv.PAPER / "data/inhouse_reductions/manifest.csv")
r = m[(m.planet == "HAT-P-30b") & (m.program == 3838) & (m.obs == 5)].iloc[0]
dur = (r.visit_end_mjd_utc - r.visit_start_mjd_utc) * 24
off = float(r.transit_centre_minus_visit_mid_h)
cw, ct = g395h_throughput()
case(
    "HAT-P-30b",
    "HAT-P-30 b",
    "G395H",
    "custom",
    segs,
    (-off - dur / 2, -off + dur / 2),
    (0.0, 6500, 4.5),
    (0.15, 6300, 4.4),
    cw,
    ct,
)
