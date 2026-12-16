"""Item 1: the Kurucz trilinear outlier on WASP-80b F322W2, corner by corner."""

import itertools

import numpy as np
import pandas as pd
import rv

st = rv.star("WASP-80 b")
w = rv.window_visits("WASP-80 b", 1185, 2)
print("star", st, "window h", np.round(w, 2))
fit = rv.Fit(st, w)
edges = rv.r100_edges(2.45, 3.95)
MODE = "JWST_NIRCam_F322W2"


def band(s):
    """Quadratic coefficients of every R = 100 bin for one limb-darkening object."""
    return np.array([rv.quad(s, a, b, MODE) for a, b in zip(edges[:-1], edges[1:])])


def summ(u_fit, u_true):
    """Mean bias, end-to-end tilt and per-bin bias of fitted against true coefficients."""
    b = np.array([fit.bias(t, f) for t, f in zip(u_true, u_fit)])
    return b.mean(), b[-1] - b[0], b


ref = band(rv.sld("mps1", st["mh"], st["teff"], st["logg"], "trilinear"))
c = pd.read_csv(rv.PAPER / "scratch/ld_grids/coeffs_WASP-80b.csv")
q = c[(c["mode"] == "F322W2") & (c["bin"] >= 0)]
for v in ["mps1_tri", "kurucz", "kurucz_tri", "stagger", "mps1"]:
    s = q[q.variant == v].sort_values("bin")[["u1", "u2"]].to_numpy()
    print("study", v, "nbin", len(s), "mean u1 u2", s.mean(0).round(4))
sref = q[q.variant == "mps1_tri"].sort_values("bin")[["u1", "u2"]].to_numpy()
print("max |mine - study| mps1_tri u:", np.abs(ref - sref).max())

print("\nKurucz corners (nearest call at the exact node) against MPS1 trilinear at the star:")
corners = {}
for mh, teff, logg in itertools.product([-0.2, -0.1], [4000, 4250], [4.5, 5.0]):
    wl, mus, inten = rv.read_node("kurucz", mh, teff, logg)
    bad = (
        np.sum(~np.isfinite(inten)),
        np.sum(np.all(inten == 0, axis=0)),
        np.sum(inten[(wl > 24500) & (wl < 39500)] <= 0),
    )
    u = band(rv.sld("kurucz", mh, teff, logg))
    corners[mh, teff, logg] = (wl, mus, inten)
    m, t, b = summ(u, ref)
    print(
        f"  MH {mh:+.1f} Teff {teff} logg {logg}: rows {inten.shape} "
        f"nonfinite/zero-cols/nonpositive-in-band {bad}; "
        f"mean u1 {u[:, 0].mean():.4f} u2 {u[:, 1].mean():.4f}; "
        f"bias mean {m:+7.1f} tilt {t:+7.1f} ppm"
    )

# my own trilinear mix of the raw files
xd = (st["mh"] - -0.2) / 0.1
yd = (int(st["teff"]) - 4000) / 250
zd = (st["logg"] - 4.5) / 0.5
print("weights xd(MH) yd(Teff) zd(logg):", round(xd, 3), round(yd, 3), round(zd, 3))
mix = 0
for (mh, teff, logg), (wl, mus, inten) in corners.items():
    wgt = (xd if mh == -0.1 else 1 - xd) * (yd if teff == 4250 else 1 - yd) * (zd if logg == 5.0 else 1 - zd)
    mix = mix + wgt * inten
u_mix = band(rv.custom(wl, mus, mix))
u_tri = band(rv.sld("kurucz", st["mh"], st["teff"], st["logg"], "trilinear"))
u_near = band(rv.sld("kurucz", st["mh"], st["teff"], st["logg"], "nearest"))
skt = q[q.variant == "kurucz_tri"].sort_values("bin")[["u1", "u2"]].to_numpy()
skn = q[q.variant == "kurucz"].sort_values("bin")[["u1", "u2"]].to_numpy()
print(
    "max |my mix - ExoTiC trilinear|:",
    np.abs(u_mix - u_tri).max(),
    " max |ExoTiC tri - study kurucz_tri|:",
    np.abs(u_tri - skt).max(),
    " nearest vs study:",
    np.abs(u_near - skn).max(),
)
for name, u in [("kurucz nearest", u_near), ("kurucz trilinear (ExoTiC)", u_tri), ("kurucz my mix", u_mix)]:
    m, t, b = summ(u, ref)
    print(f"  {name}: bias mean {m:+7.1f} tilt {t:+7.1f} max {b[np.argmax(abs(b))]:+7.1f}")

print("\nMPS1 cuboid corners for WASP-80 (smoothness of the reference):")
for mh, teff, logg in itertools.product([-0.15, -0.1], [4100, 4200], [4.6, 4.7]):
    u = band(rv.sld("mps1", mh, teff, logg))
    m, t, b = summ(u, ref)
    print(
        f"  MH {mh:+.2f} Teff {teff} logg {logg}: mean u1 {u[:, 0].mean():.4f} u2 {u[:, 1].mean():.4f}; "
        f"bias mean {m:+7.1f} tilt {t:+7.1f}"
    )
for g, node in [("mps2", (-0.15, 4100, 4.7)), ("stagger", (0.0, 4500, 4.5)), ("mps1", (0.0, 4500, 4.5))]:
    u = band(rv.sld(g, *node))
    m, t, b = summ(u, ref)
    print(
        f"  {g} at {node}: mean u1 {u[:, 0].mean():.4f} u2 {u[:, 1].mean():.4f}; "
        f"bias mean {m:+7.1f} tilt {t:+7.1f} max {b[np.argmax(abs(b))]:+7.1f}"
    )

# flux-weighting: intensity scale of the 4000 K and 4250 K corners at 3 um, and the 1D profile
for key in [(-0.1, 4000, 4.5), (-0.1, 4250, 4.5), (-0.1, 4000, 5.0), (-0.1, 4250, 5.0)]:
    wl, mus, inten = corners[key]
    k = np.argmin(abs(wl - 30000))
    print(
        key,
        "wl",
        wl[k],
        "I(mu=1)",
        inten[k, 0],
        "I(mu)/I(1) at mu",
        mus[[3, 7, 12]],
        (inten[k, [3, 7, 12]] / inten[k, 0]).round(4),
    )
