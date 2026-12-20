"""Review check: brute-force step-model I(mu) and quadratic u over real bins, against the repaired driver path.

usage: review_brute.py   (Eureka! Python -E -s; reads the Stage 4 models and bins under data/inhouse_reductions/)

Each model row is held over its interval and the band integrated on 10^6 points; the driver's Eureka! path
(generate_LD with both repairs) is compared with it, and with ExoTiC-LD as shipped.
"""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

P = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(P / "code" / "reduction_pipeline"))
import ld_repairs  # noqa: E402
import reduce  # noqa: E402
from eureka.S4_generate_lightcurves import generate_LD  # noqa: E402
from exotic_ld import StellarLimbDarkening  # noqa: E402
from exotic_ld.ld_laws import quadratic_ld_law  # noqa: E402

LDD = str(P / "data" / "reduction_reference_files" / "exotic_ld_data")
IR = P / "data" / "inhouse_reductions"
orig = StellarLimbDarkening._integrate_I_mu
SENS = {"SOSSo1": "JWST_NIRISS_SOSSo1", "G395H": "JWST_NIRSpec_G395H", "MIRI": "JWST_MIRI_LRS"}


def load(model):
    """Wavelengths (A), mu and intensities of a driver model file, in ExoTiC-LD's order."""
    w = np.genfromtxt(model, skip_header=2, usecols=[0]) * 1e4
    mus = np.flip(np.genfromtxt(model, skip_header=1, max_rows=1))
    inten = np.flip(np.genfromtxt(model, skip_header=2)[:, 1:], axis=1)
    return w, mus, inten


def brute(w, inten, sw, st, a, b, edges=None):
    """I(mu) of the band, each row held over its interval (midpoints, or the given rows and lower edges)."""
    a2, b2 = max(a, sw[0]), min(b, sw[-1])
    x = np.linspace(a2, b2, 1_000_001)
    tp = np.interp(x, sw, st)
    if edges is None:  # uniform-spacing region: interval edges are the midpoints between rows
        r = np.searchsorted(0.5 * (w[1:] + w[:-1]), x)
    else:
        rows, e = edges
        r = np.searchsorted(w, rows)[np.searchsorted(e, x) - 1]
    out = np.trapz(tp[:, None] * inten[r], x, axis=0)
    return out / out[0], np.unique(w[r])


def fit(sld, i_mu, minmu=0.1):
    """ExoTiC-LD's quadratic fit to a given I(mu)."""
    sld.I_mu = i_mu
    return np.asarray(sld._fit_ld_law(quadratic_ld_law, minmu, False))


def special_edges(special, w):
    """Explicit rows and edges where the spacing changes, or None for the midpoints."""
    if special == "anch":
        kk = int(np.searchsorted(w, 9000.0))
        ee = np.empty(w.size + 1)
        ee[kk] = 9000.0
        for i in range(kk - 1, -1, -1):
            ee[i] = 2 * w[i] - ee[i + 1]
        sel = (w > 8000) & (w < 9000)
        return w[sel], np.append(ee[:-1][sel], ee[1:][sel][-1])
    if special == "6p4":
        rows = w[(w > 60000) & (w < 70000)]
        return rows, np.concatenate([rows[rows < 64000] - 100, rows[rows > 64000] - 200, [rows[-1] + 200]])
    if special == "1um":
        rows = w[(w > 9000) & (w < 11000)]
        return rows, np.concatenate([rows[rows < 1e4] - 10, rows[rows > 1e4] - 25, [rows[-1] + 25]])
    return None


cases = [
    ("SOSS o1 first bin", "HAT-P-12b_SOSS/order1", "pub", 0.854, "niriss", {"s4_order": 1}, "SOSSo1", None),
    (
        "SOSS o1 first bin, anchored edges",
        "HAT-P-12b_SOSS/order1",
        "pub",
        0.854,
        "niriss",
        {"s4_order": 1},
        "SOSSo1",
        "anch",
    ),
    ("MIRI sci bin across 6.4 um", "WASP-39b_MIRI_LRS/mirimage", "sci", 6.4, "miri", {"filter": "LRS"}, "MIRI", "6p4"),
    ("SOSS o1 bin across 1.0 um", "HAT-P-12b_SOSS/order1", "pub", 1.0, "niriss", {"s4_order": 1}, "SOSSo1", "1um"),
    ("G395H nrs1 near 3.29", "WASP-39b/nrs1", "pub", 3.29, "nirspec", {"filter": "G395H"}, "G395H", None),
    ("G395H nrs2 SO2 band", "WASP-39b/nrs2", "pub", 4.05, "nirspec", {"filter": "G395H"}, "G395H", None),
    (
        "G395H nrs1 first sci bin (custom tp)",
        "WASP-39b/nrs1",
        "sci",
        2.77,
        "nirspec",
        {"filter": "G395H"},
        "G395H",
        None,
    ),
    ("MIRI LRS near 7.5", "WASP-39b_MIRI_LRS/mirimage", "pub", 7.5, "miri", {"filter": "LRS"}, "MIRI", None),
]
ld_repairs.repair_ld_bands()
ld_repairs.repair_ld_integration()
for name, tgt, var, near, inst, extra, sens, special in cases:
    t, det = tgt.split("/")
    model = IR / t / "ecf" / det / f"s4_{var}" / reduce.LD_MODEL_FILE
    lo, hi = np.loadtxt(IR / t / det / f"bins_{var}.txt", unpack=True, ndmin=2)
    k = int(np.flatnonzero((lo <= near) & (hi > near))[0]) if near > lo.min() else 0
    a, b = lo[k] * 1e4, hi[k] * 1e4
    w, mus, inten = load(model)
    sw, st = np.loadtxt(f"{LDD}/Sensitivity_files/{SENS[sens]}_throughput.csv", skiprows=1, delimiter=",").T
    edges = special_edges(special, w)
    i_b, used = brute(w, inten, sw, st, a, b, edges)
    meta = SimpleNamespace(
        exotic_ld_file=None,
        inst=inst,
        exotic_ld_grid="custom",
        custom_si_grid=str(model),
        exotic_ld_direc=LDD,
        minmu=0.1,
        isplots_S4=0,
        verbose=False,
        wave_low=np.array([lo[k]]),
        wave_hi=np.array([hi[k]]),
        nspecchan=1,
        **extra,
    )
    spec = SimpleNamespace(wave_1d=SimpleNamespace(attrs={"wave_units": "microns"}))
    log = SimpleNamespace(writelog=lambda *_a, **_k: None)
    rec = {}
    rep = StellarLimbDarkening._integrate_I_mu

    def spy(self, wr, mode, cw, ct, rep=rep, rec=rec):
        """The repaired integrator, recording the throughput the driver passes."""
        rec.update(mode=mode, cw=cw, ct=ct)
        return rep(self, wr, mode, cw, ct)

    spy.whole_band = True
    StellarLimbDarkening._integrate_I_mu = spy
    q_driver = generate_LD.exotic_ld(meta, spec, log)[1][0]
    StellarLimbDarkening._integrate_I_mu = rep
    sld = StellarLimbDarkening(
        ld_data_path=LDD, ld_model="custom", custom_wavelengths=w, custom_mus=mus, custom_stellar_model=inten
    )
    if rec["mode"] == "custom":
        sw, st = np.asarray(rec["cw"]), np.asarray(rec["ct"])
        i_b, used = brute(w, inten, sw, st, a, b, edges)
        print(
            f"{name}: driver used custom throughput {sw[0]:.1f}-{sw[-1]:.1f} A; bin {lo[k]:.6f}-{hi[k]:.6f} rows "
            f"{np.round(used / 1e4, 5).tolist()}"
        )
        q_b = fit(sld, i_b)
        print(
            f"   quad driver {np.round(q_driver, 5)} brute {np.round(q_b, 5)} diff {np.abs(q_driver - q_b).max():.1e}"
        )
        continue
    sld._integrate_I_mu([a, b], SENS[sens], None, None)
    i_rep = sld.I_mu.copy()
    StellarLimbDarkening._integrate_I_mu = orig
    sld._integrate_I_mu([a, b], SENS[sens], None, None)
    i_orig = sld.I_mu.copy()
    StellarLimbDarkening._integrate_I_mu = rep
    q_b, q_o = fit(sld, i_b), fit(sld, i_orig)
    print(f"{name}: bin {lo[k]:.6f}-{hi[k]:.6f} um, rows {np.round(used / 1e4, 5).tolist()}")
    print(
        f"   max|I_mu repair - brute| {np.abs(i_rep - i_b).max():.2e}; quad driver {np.round(q_driver, 5)} brute "
        f"{np.round(q_b, 5)} diff {np.abs(q_driver - q_b).max():.1e}; shipped ExoTiC-LD {np.round(q_o, 5)} "
        f"(du {np.round(q_o - q_b, 4)})"
    )
