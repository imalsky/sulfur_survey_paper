"""Least-squares free-chemistry fits of WASP-107b from many starts (petitRADTRANS), with and without a star term.

    python fit.py DATA CASE NSTART NPROC      CASE: none | star; writes DATA_CASE.npz

Constant abundances of eight gases, temperature linear in log pressure between 1e-6 and 0.1 bar (constant beyond), a
power-law cloud, a grey deck, mass with its prior, radius. Offsets are free. star: one temperature, one cover a visit
(0-30 %). DATA:GROUP keeps one group of the spectrum, DATA:!GROUP leaves one out.
"""

import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from fwd import CIA, G_NEWTON, GASES, HE_OVER_H2, P_REF, WL_CLOUD, Model
from scipy.optimize import least_squares

HERE = Path(__file__).parent
spec, case, nstart, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
name, _, sub = spec.partition(":")
o = np.load(HERE / f"{name}.npz")
g = o["group"].astype(str)
keep = np.ones(len(g), bool) if not sub else (g != sub[1:] if sub[0] == "!" else g == sub)
lo, hi, y, s, log_s = (o[k][..., keep] for k in ("wl_lo", "wl_hi", "depth", "sigma", "log_s"))
g = g[keep]
groups = list(dict.fromkeys(g))
RP, RS, M0 = 6.556707e9, 4.570749e10, 306.18 * 6.556707e9**2 / G_NEWTON
model = Model(lo, hi)
order = np.argsort((lo + hi) / 2)
P0 = ["T_top", "T_deep", *GASES, "lnR0", "m", "log_kappa", "alpha", "log_pdeck"]
LO = [250.0, 250.0] + [-12.0] * 8 + [-0.25, 0.85, -7.0, 0.0, -6.0]
HI = [1500.0, 2500.0] + [-0.5] * 8 + [0.25, 1.15, 1.0, 12.0, 1.0]
visit = {q: ("G395H" if q in ("NRS1", "NRS2") else q) for q in groups}
vis = list(dict.fromkeys(visit.values()))
teff = float(o["teff"])
if case == "star":
    P0, LO, HI = (
        P0 + ["T_het"] + [f"f_{v}" for v in vis],
        LO + [2650.0] + [0.0] * len(vis),
        HI + [5300.0] + [0.3] * len(vis),
    )
LO, HI = np.array(LO), np.array(HI)
iv = np.array([vis.index(visit[q]) for q in g])
A = np.array([(g == q).astype(float) for q in groups[1:]]).T / s[:, None] if len(groups) > 1 else np.zeros((len(g), 0))
Q = np.linalg.qr(A)[0]


def depth(x):
    """Return the model's transit depth in every bin."""
    p = dict(zip(P0, x))
    lp = np.log10(model.p)
    T = p["T_top"] + (p["T_deep"] - p["T_top"]) * np.clip((lp + 6) / 5, 0, 1)
    vmr = {k: 10 ** p[k] for k in GASES}
    tot = sum(vmr.values())
    if tot > 0.9:
        vmr = {k: 0.9 * v / tot for k, v in vmr.items()}
    one = np.ones(len(model.p))
    h2 = (1 - sum(vmr.values())) / (1 + HE_OVER_H2)
    he = h2 * HE_OVER_H2
    mmw = h2 * 2.016 + he * 4.0026 + sum(v * model.mol[k] for k, v in vmr.items())
    mf = {model.names[k]: v * model.mol[k] / mmw * one for k, v in vmr.items()}
    mf["H2"], mf["He"] = h2 * 2.016 / mmw * one, he * 4.0026 / mmw * one
    rp = RP * np.exp(p["lnR0"])
    _, r, _ = model.rt.calculate_transit_radii(
        temperatures=T,
        mass_fractions=mf,
        mean_molar_masses=mmw * one,
        reference_gravity=G_NEWTON * M0 * p["m"] / rp**2,
        planet_radius=rp,
        reference_pressure=P_REF,
        variable_gravity=True,
        opaque_cloud_top_pressure=10 ** p["log_pdeck"],
        power_law_opacity_350nm=10 ** p["log_kappa"] * (0.35 / WL_CLOUD) ** (-p["alpha"]),
        power_law_opacity_coefficient=-p["alpha"],
    )
    d = model.bin @ (r / RS) ** 2
    if case == "star":
        at = lambda t: np.array([np.interp(t, o["teff_k"], c) for c in log_s.T])
        f = np.array([p[f"f_{v}"] for v in vis])[iv]
        d = d / (1 - f * (1 - np.exp(at(p["T_het"]) - at(teff))))
    return d


def res(u):
    """Return the residuals (sigma) at scaled parameters `u`, offsets fitted, with the mass prior as the last one."""
    x = LO + (HI - LO) * u
    try:
        r = (y - depth(x)) / s
    except Exception:
        return np.full(len(y) + 1, 1e3)
    r = np.where(np.isfinite(r), r, 1e3)
    return np.append(r - Q @ (Q.T @ r), (x[P0.index("m")] - 1) / 0.0385)


def run(seed):
    """Return the best fit from one random start: chi-square, parameters, residuals and calls."""
    rng = np.random.default_rng(seed)
    cand = []
    for _ in range(25):
        u = rng.uniform(0.03, 0.97, len(P0))
        for k, a, b in (
            ("H2O", -4, -1),
            ("CO", -5, -1),
            ("CO2", -6, -2),
            ("CH4", -8, -4),
            ("NH3", -8, -4),
            ("SO2", -8, -4),
            ("lnR0", -0.12, 0.08),
            ("T_top", 300, 900),
            ("T_deep", 400, 1500),
            ("log_kappa", -6, 0),
            ("alpha", 0, 4),
            ("log_pdeck", -4, 1),
            ("m", 0.97, 1.03),
        ):
            i = P0.index(k)
            u[i] = (rng.uniform(a, b) - LO[i]) / (HI[i] - LO[i])
        if case == "star":
            u[-len(vis) :] = rng.uniform(0.02, 0.4, len(vis))
        cand.append((float((res(u) ** 2).sum()), u))
    u = min(cand, key=lambda c: c[0])[1]
    f = least_squares(
        res, np.clip(u, 1e-3, 1 - 1e-3), bounds=(0, 1), diff_step=2e-3, max_nfev=int(NFEV), x_scale=0.1, loss="linear"
    )
    return 2 * f.cost, LO + (HI - LO) * f.x, f.fun[:-1], f.nfev


NFEV = 40
if __name__ == "__main__":
    t = time.time()
    for i in range(3):
        depth(LO + (HI - LO) * (0.5 + 0.01 * i))
    print(f"{spec} {case}: {len(y)} bins, {(time.time() - t) / 3:.2f} s a spectrum", flush=True)
    if nstart == 0:
        sys.exit()
    with get_context("fork").Pool(nproc) as pool:
        out = pool.map(run, range(nstart), chunksize=1)
    out.sort(key=lambda v: v[0])
    c = np.array([v[0] for v in out])
    b = out[0]
    np.savez(
        HERE / f"{name}{'_' + sub.replace('!', 'no') if sub else ''}_{case}.npz",
        chi2=c,
        x=np.array([v[1] for v in out]),
        r=np.array([v[2] for v in out]),
        names=P0,
        wl=(lo + hi) / 2,
        sigma=s,
        group=g,
    )
    print(
        f"{spec} {case}: {(time.time() - t) / 60:.1f} min; chi2 of the best starts {np.round(c[:8])}",
        f"for {len(y)} bins; by group",
        {q: f"{(b[2][g == q] ** 2).sum():.0f}/{(g == q).sum()}" for q in groups},
    )
    print("   ", " ".join(f"{n} {v:.2f}" for n, v in zip(P0, b[1])), flush=True)
