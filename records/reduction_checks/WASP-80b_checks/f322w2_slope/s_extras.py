"""Numbers quoted in the report beside the case table: the LSQ gate, their recipe with its own LSQ errors, Table 1
against epf orbit inside their recipe, BIC of the quadratic trend, the q1/q2 shift range, the Pegasus checks per
case, the Pegasus offset against the F444W overlap, and per-channel preference at the two best shared orbits.
Run after run_cases.py and s_orbit_ld.py.
"""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib322 as F  # noqa: E402

LOG = Path(__file__).resolve().parent / "logs"
LC = F.load()
prod = F.production()
w = prod.wave.to_numpy()
_, d_pub, e_pub = F.reference()
pw, _, d_peg, e_peg = F.pegasus()
sig = np.hypot(prod.e.to_numpy(), e_pub)


def case(n):
    return pd.read_csv(LOG / f"case_{n}.csv")


base = case("base")
d = base.d - prod.d
print(
    "gate: LSQ base - production depth rms %.2f ppm, mean %+.2f, largest %.2f; LSQ/emcee error median %.3f"
    % (np.sqrt(np.mean(d**2)), d.mean(), np.abs(d).max(), np.median(base.e / prod.e))
)

a = case("all_theirs")
s = F.bar_slope(w, a.d.to_numpy(), a.e.to_numpy(), d_pub, e_pub)
print("all theirs, own LSQ errors:", {k: round(float(v), 3) for k, v in s.items()})
b = case("all_theirs_table1_orbit")
print(
    "Table 1 - epf orbit inside their recipe: slope %+.2f ppm/um, mean depth %+.1f ppm"
    % (F.fixed_slope(w, (b.d - a.d).to_numpy(), sig), (b.d - a.d).mean())
)

q = case("quad_trend")
dchi = float((q.chi2 - base.chi2).sum())
print(
    "quadratic trend: dchi2 %.1f for 100 parameters, BIC change %+.0f (n %d per channel)"
    % (dchi, dchi + 100 * np.log(base.n.median()), base.n.median())
)

q_th, _ = F.their_ld()
q_ou = F.u_to_q(LC["ld_quad"])
r = (q_th[:, 0] - q_ou[:, 0]) / q_ou[:, 0]
print(
    "q1 theirs/ours - 1: min %.3f max %.3f mean %.3f; q2 theirs - ours: min %+.4f max %+.4f"
    % (r.min(), r.max(), r.mean(), (q_th[:, 1] - q_ou[:, 1]).min(), (q_th[:, 1] - q_ou[:, 1]).max())
)

print("\nAgainst the Pegasus fiducial (all four statistics; production errors):")
for n in ("base", "ld_theirs", "all_theirs", "all_theirs_but_ld"):
    c = case(n)
    s = F.bar_slope(w, c.d.to_numpy(), prod.e.to_numpy(), d_peg, e_peg)
    print(f"  {n:20s}", {k: round(float(v), 3) for k, v in s.items()})
for ld in ("ours", "theirs"):
    c = pd.read_csv(LOG / f"orbit_ld_depths_{ld}.csv")
    s = F.bar_slope(w, c.d.to_numpy(), prod.e.to_numpy(), d_peg, e_peg)
    print(f"  shared best orbit, {ld} LD", {k: round(float(v), 3) for k, v in s.items()})
s = F.bar_slope(w, prod.d.to_numpy(), prod.e.to_numpy(), d_peg, e_peg)
print("  production", {k: round(float(v), 3) for k, v in s.items()})

# Pegasus F322W2 'offset' file against the F444W Pegasus table on the three shared bins (Sec. 3.7.1)
p444 = np.loadtxt(f"{F.RAW}/zenodo_24953069/WASP80b_transmission_NIRCam444_gaussian_spot.txt", skiprows=1)
eur = np.loadtxt(F.EUREKA_DAT)
shared = [3.8975, 3.9125, 3.9275]
i3 = [int(np.flatnonzero(np.isclose(pw, x))[0]) for x in shared]
i4 = [int(np.flatnonzero(np.isclose(p444[:, 0], x))[0]) for x in shared]
m3 = np.average(d_peg[i3], weights=1 / e_peg[i3] ** 2)
m4 = np.average(p444[i4, 2] * 1e6, weights=1 / (p444[i4, 3] * 1e6) ** 2)
print(
    "\nPegasus overlap 3.89-3.935 um: F322W2 file %.1f ppm, F444W file %.1f ppm, difference %+.1f ppm"
    % (m3, m4, m3 - m4)
)
print(
    "Pegasus F322W2 mean - Eureka F322W2 mean (all 100 bins, weighted): %+.1f ppm"
    % (np.average(d_peg, weights=1 / e_peg**2) - np.average(eur[:, 2] * 1e6, weights=1 / (eur[:, 3] * 1e6) ** 2))
)

# Per-channel chi-square at the two best shared orbits (logs/orbit_ld.csv)
o = pd.read_csv(LOG / "orbit_ld.csv").set_index("ld")
_, U_TH = F.their_ld()
LDS = {"ours": LC["ld_quad"], "theirs": U_TH}


def one(args):
    ld, ch = args
    x = o.loc[ld]
    orbit = {"t0": F.OURS_ORBIT["t0"] + x.dt0_s / 86400, "per": F.OURS_ORBIT["per"], "a": x.a, "inc": x.inc}
    return F.Fitter(LC, ch, LDS[ld][ch], orbit=orbit).fit()["chi2"]


with Pool(8) as pool:
    c_ou = np.array(pool.map(one, [("ours", ch) for ch in range(100)]))
    c_th = np.array(pool.map(one, [("theirs", ch) for ch in range(100)]))
sm = prod.scatter_mult.to_numpy()
print(
    "\nshared best orbits: chi2 theirs - ours %+.1f raw, %+.1f scaled by each channel's scatter_mult^2; "
    "%d of 100 channels prefer theirs" % ((c_th - c_ou).sum(), ((c_th - c_ou) / sm**2).sum(), np.sum(c_th < c_ou))
)
print("points per channel %d, total %d" % (base.n.median(), base.n.sum()))
