"""G395 known-answer test of the band integrations against Stagger, with the driver's own integrators.

usage: g395_step.py LD_DIR MODELS_DIR HOSTS_TXT OUT_CSV NPROC   (Eureka! Python -E -s, OMP_NUM_THREADS=1)
HOSTS_TXT is records/reduction_checks/ld_grids/band_rows/hosts.txt; MODELS_DIR holds each host's prefetch_ld.py model,
as that folder's run.sh writes them.

As records/reduction_checks/ld_grids/band_rows/stagger_truth.py, with these changes:
- each bin is its own band [lo, hi] (the driver's repair_ld_bands), not lo to the next lo;
- the truth is the nearest Stagger node integrated exactly over the band (as the SOSS study's STG), throughput linear;
- Stagger is averaged over the Kurucz intervals of the driver (ld_repairs.LD_ROW_EDGE_AA recursion), over the whole
  stretch from below the anchor to past the last band, so the driver's edge recursion sees the anchor;
- arms on that averaged model: A ExoTiC-LD as shipped, B the earlier linear repair (linear_repair.py), STEP the
  driver's repair (ld_repairs.py); MID: Stagger averaged over midpoint intervals and held over them (the
  G395 record's option C, integrated exactly);
- depth error: Rp alone on +-0.15 d, the visit's orbit (the G395 record's method).
"""

import importlib.util
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from exotic_ld import StellarLimbDarkening
from exotic_ld.ld_laws import quadratic_ld_law

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[3]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PAPER / "records" / "reduction_checks" / "ld_grids" / "band_rows"))
import ld_patch  # noqa: E402
from stagger_truth import MU_MIN, SO2_UM, depth_error  # noqa: E402

AA = 1e4
PAD_AA = 1000.0
SHIPPED = StellarLimbDarkening._integrate_I_mu


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _grab(module):
    StellarLimbDarkening._integrate_I_mu = SHIPPED
    module.repair_ld_integration()
    f = StellarLimbDarkening._integrate_I_mu
    StellarLimbDarkening._integrate_I_mu = SHIPPED
    return f


ld_repairs = _load("ld_repairs", PAPER / "code" / "reduction_pipeline" / "ld_repairs.py")
STEP = _grab(ld_repairs)
LINEAR = _grab(_load("linear_repair", HERE / "linear_repair.py"))
ARMS = {"A": SHIPPED, "B": LINEAR, "STEP": STEP}


def driver_edges(rows):
    """The driver's interval edges (the same recursion as ld_repairs.repair_ld_integration)."""
    return ld_patch.interval_edges(rows, ld_repairs.LD_ROW_EDGE_AA)


def average(sw, si, edges):
    """Mean of the model rows in each interval between consecutive edges (A)."""
    return np.array([si[(sw >= a) & (sw < b)].mean(axis=0) for a, b in zip(edges[:-1], edges[1:], strict=True)])


def reduction_folder(t):
    """The host's in-house reduction."""
    kept = "records/reduction_checks/not_in_survey" if t == "WASP-94Ab" else "data/inhouse_reductions"
    return PAPER / kept / t


def run(job):
    """Every arm on the science bins of one host and detector, as depth errors (ppm) against the truth."""
    t, det, direc, models, mode, feh, teff, logg, per = job
    bins = reduction_folder(t) / det / "bins_sci.txt"
    orbit_file = reduction_folder(t) / "orbit.json"
    if not orbit_file.exists():  # WASP-94Ab: removed at 731e7a1 pending its refit; the earlier one is saved here
        orbit_file = HERE / "orbits" / f"{t}.json"
        print(f"{t}: orbit from {orbit_file.name} (git 731e7a1^)", flush=True)
    orbit = json.loads(orbit_file.read_text())["detectors"][det]
    lo, hi = np.loadtxt(bins, unpack=True)
    st = StellarLimbDarkening(feh, teff, logg, "stagger", direc, verbose=0)
    sw, mus, si = st.stellar_wavelengths.astype(float), st.mus.astype(float), st.stellar_intensities.astype(float)
    tw, tp = st._read_sensitivity_data(mode)
    inside = (lo * AA >= tw[0]) & (hi * AA <= tw[-1])
    la, ha = lo[inside] * AA, hi[inside] * AA

    rows = np.genfromtxt(Path(models) / f"{t}.txt", skip_header=2, usecols=[0]) * AA
    span = (rows > min(ld_repairs.LD_ROW_EDGE_AA, la[0]) - PAD_AA) & (rows < ha[-1] + PAD_AA)
    e_all = driver_edges(rows)
    k = np.flatnonzero(span)
    ek = e_all[np.r_[k, k[-1] + 1]]
    rk = rows[k]
    if not np.all((ek[:-1] < rk) & (rk < ek[1:])):
        raise RuntimeError(f"{t}: driver edges do not bracket the rows in the span")
    coarse = average(sw, si, ek)
    near = (rows > la[0] - PAD_AA) & (rows < ha[-1] + PAD_AA)
    rm = rows[near]
    em = np.concatenate([[1.5 * rm[0] - 0.5 * rm[1]], 0.5 * (rm[:-1] + rm[1:]), [1.5 * rm[-1] - 0.5 * rm[-2]]])
    xs_mid, ys_mid = ld_patch.step_sampled(rm, average(sw, si, em), em, la[0] - PAD_AA, ha[-1] + PAD_AA)

    sld = StellarLimbDarkening(
        ld_data_path=direc,
        ld_model="custom",
        custom_wavelengths=rk,
        custom_mus=mus,
        custom_stellar_model=coarse,
        verbose=0,
    )
    co = {name: [] for name in ("TRUTH", *ARMS, "MID")}
    for a, b in zip(la, ha, strict=True):
        for name, f in ARMS.items():
            StellarLimbDarkening._integrate_I_mu = f
            co[name].append(sld.compute_quadratic_ld_coeffs([a, b], mode, mu_min=MU_MIN))
        StellarLimbDarkening._integrate_I_mu = SHIPPED
        for name, (x, y) in (("TRUTH", (sw, si)), ("MID", (xs_mid, ys_mid))):
            i_mu = ld_patch.band_integral(a, b, x, y, tw, tp)
            sld.I_mu = i_mu / i_mu[0]
            co[name].append(np.asarray(sld._fit_ld_law(quadratic_ld_law, MU_MIN, False), float))
    co = {kk: np.array(v) for kk, v in co.items()}
    mid = 0.5 * (la + ha) / AA
    n_rows = np.array([np.sum((rows > a) & (rows < b)) for a, b in zip(la, ha, strict=True)])
    out = []
    for i in range(la.size):
        r = {
            "target": t,
            "det": det,
            "lo_um": la[i] / AA,
            "hi_um": ha[i] / AA,
            "mid_um": mid[i],
            "n_rows": n_rows[i],
            "so2": SO2_UM[0] <= mid[i] <= SO2_UM[1],
            "depth_ppm": orbit["rp"] ** 2 * 1e6,
        }
        for name in (*ARMS, "MID"):
            r[name] = depth_error(orbit, per, co["TRUTH"][i], co[name][i])
        out.append(r)
    return out


def main():
    """Run every G395 host and detector, write the table and print the summary."""
    direc, models, hosts, out_csv, nproc = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
    jobs = []
    for line in Path(hosts).read_text().splitlines():
        t, feh, teff, logg, mode, per = line.split()
        for det in ("nrs1", "nrs2"):
            if (reduction_folder(t) / det / "bins_sci.txt").exists():
                jobs.append((t, det, direc, models, mode, float(feh), int(float(teff)), float(logg), float(per)))
    with Pool(nproc) as pool:
        res = pool.map(run, jobs, chunksize=1)
    d = pd.DataFrame([r for rr in res for r in rr])
    d.to_csv(out_csv, index=False)
    arms = ["A", "B", "STEP", "MID"]
    for (t, det), g in d.groupby(["target", "det"], sort=False):
        parts = []
        for a in arms:
            i = g[a].abs().idxmax()
            s = f"{a} rms {np.sqrt((g[a] ** 2).mean()):5.2f} max {g[a][i]:+6.2f}@{g.mid_um[i]:.3f}"
            if g.so2.any():
                s += f" so2 {g[a][g.so2].abs().max():5.2f}"
            parts.append(s)
        print(f"{t:10s} {det} ({len(g)} bins): " + " | ".join(parts))
    print("\nall G395 science bins:", len(d))
    for a in arms:
        i = d[a].abs().idxmax()
        rms = d.groupby(["target", "det"])[a].apply(lambda x: np.sqrt((x**2).mean()))
        j = d[d.so2][a].abs().idxmax()
        print(
            f"  {a:5s} rms per detector {rms.min():.2f}-{rms.max():.2f} | largest {d[a][i]:+6.2f} ppm "
            f"({d.target[i]} {d.det[i]} {d.mid_um[i]:.3f} um, {d.n_rows[i]} rows) | largest SO2 {d[a][j]:+5.2f} "
            f"({d.target[j]} {d.det[j]} {d.mid_um[j]:.3f} um) | SO2 worse than A on "
            f"{sum((g[a].abs().max() > g['A'].abs().max()) for _, g in d[d.so2].groupby(['target', 'det']))}"
            f"/{d[d.so2].groupby(['target', 'det']).ngroups} detectors"
        )


if __name__ == "__main__":
    main()
