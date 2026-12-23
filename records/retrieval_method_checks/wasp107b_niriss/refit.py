"""WASP-107b: each near-infrared bin refitted with fixed or free limb darkening, own or one orbit, bump masked or in."""

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

S = Path(__file__).resolve().parent
sys.argv = ["x", "WASP-107b", "none"]
SRC = S.parents[1] / "reduction_checks/shared_orbit_position_terms/run_planet.py"
code = SRC.read_text()
exec(compile(code[: code.index("\nD = [load(")], str(SRC), "exec"))
D = {
    ("NIRISS" if v.endswith("SOSS") else "NRS1" if det == "nrs1" else v.split("_")[1]): load(v, det)
    for v, det in (
        ("WASP-107b_SOSS", "order1"),
        ("WASP-107b_G395H", "nrs1"),
        ("WASP-107b_F322W2", "nrcalong"),
        ("WASP-107b_F444W", "nrcalong"),
    )
}
ONE = {"fixed": (18.087, 0.1011), "free": (18.0673, 0.1203)}
CASES = [
    ("as now", "fixed", 0, 0),
    ("other grid (Stagger)", "stagger", 0, 0),
    ("LD prior 0.05", "prior", 0, 0),
    ("LD free", "free", 0, 0),
    ("one orbit", "fixed", 1, 0),
    ("one orbit, bump masked", "fixed", 1, 1),
    ("LD free, one orbit", "free", 1, 0),
    ("LD free, one orbit, bump masked", "free", 1, 1),
]


def job(a):
    """Return one bin's depth, error, chi-square, number of points and limb darkening under one case."""
    g, c, k = a
    d = D[g]
    _, ld, one, cut = CASES[c]
    o = dict(d["orbit"])
    if one:
        x, b = ONE["free" if ld == "free" else "fixed"]
        o.update(a=x, inc=float(np.degrees(np.arccos(b / x))))
    mask = np.array(d["mask"][k], bool).copy()
    if cut and g == "NIRISS":
        m = (d["time"] - o["t0"]) * 1440
        mask |= (m >= 51.5) & (m < 71.5)
    u = d["ld"][k] if ld != "stagger" else ALT[g][k]
    r = rlib.fit_channel(
        d["time"],
        d["flux"][k],
        d["err"][k],
        mask,
        o,
        u,
        steps=d["steps"],
        clip=d["clip"],
        regs=ramp_term(d, d["r1"][k] if d["r1"] is not None else None) or None,
        ld_mode={"prior": "prior", "free": "free"}.get(ld, "fixed"),
        ld_sigma=0.05,
    )
    return r[0], r[1], r[3], r[4], *r[2]


ALT = {}
for g, d in D.items():
    try:
        ALT[g] = alt_ld(d)[0]
    except Exception as e:
        print("no other grid", g, repr(e)[:100])
        ALT[g] = d["ld"]
if __name__ == "__main__":
    out = {}
    with Pool(5) as p:
        for g, d in D.items():
            n = len(d["flux"])
            out["R_" + g] = np.array(
                p.map(job, [(g, c, k) for c in range(len(CASES)) for k in range(n)], chunksize=4), float
            ).reshape(len(CASES), n, 6)
            out["lo_" + g], out["hi_" + g], out["prod_" + g] = d["lo"], d["hi"], d["prod"]
            R = out["R_" + g]
            print(
                g,
                n,
                "refit minus production, ppm: max",
                np.nanmax(abs(R[0, :, 0] * 1e6 - d["prod"])).round(1),
                "| light-curve chi2 rise of fixed over free, scaled:",
                np.nansum((R[0, :, 2] / R[3, :, 2] - 1) * R[3, :, 3]).round(0),
                "Stagger over free:",
                np.nansum((R[1, :, 2] / R[3, :, 2] - 1) * R[3, :, 3]).round(0),
                "expected",
                2 * n,
            )
    np.savez(S / "refit.npz", cases=[c[0] for c in CASES], **out)
