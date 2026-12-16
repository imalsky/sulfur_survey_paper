"""Build every survey case: product spectra, vulcan3 config, atmosphere and UV files, and the run spec.

Run from this folder: python build_survey.py [case ...]. The planet table is planets.py; every rule applied here is in
docs/methods.md and docs/extensive_methods.md "Building the fit input". A case is refused by name, and nothing is written for
it, when one of its in-house spectra is missing, failed its comparison or was reduced under an older Stage 1-3
recipe, or when a file it would write is a reference of the reduction pipeline's pass bar.
"""
import csv
import importlib.util
import json
import re
import tomllib
import sys
from pathlib import Path

import numpy as np

import nominal
import uv
from planets import PLANETS, RAW

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
REPO = PAPER.parent / "vulcan-retrieval"  # specs, spectra and configs are written into the retrieval repo
TABLES = PAPER / "records/planet_parameters"
REDUCED = PAPER / "data/inhouse_reductions"
DRIVER = PAPER / "code/reduction_pipeline"
RSUN, MJUP, AU = 6.957e10, 1.89813e30, 1.495978707e13
HEADER = ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n"

WL_LO, WL_HI = 1.02, 5.25  # um: the fit window of every group but MIRI
WL_LO_MIRI, WL_HI_MIRI = 5.0, 10.0  # um: a MIRI LRS bin enters a fit only if it lies wholly inside (docs/methods.md "Data")
# um: slack on a bin edge. Published edges are rebuilt from printed centres and widths, so an edge that sits on a
# limit, or two bins that only touch, can differ by the print rounding.
EDGE_TOL = 1e-6
MIN_BINS = 2  # the retrieval reads a product of two or more bins
OUTLIER_SIGMA = 5.0  # a bin this many of its own errors from the median of its six neighbours is listed
OUTLIER_HALF_WINDOW = 3  # neighbours on each side
LN = np.log


# ---- readers: each returns centre, full width (NaN if not given), depth (Rp/Rs)^2 and its error -------------------
def read_tbl(path):
    rows = [ln.split() for ln in open(path) if ln.strip() and ln[0] not in "\\|"]
    wl = np.array([float(r[0]) for r in rows])
    bw = np.array([np.nan if r[1] == "null" else float(r[1]) for r in rows])
    dep = np.array([float(r[2]) for r in rows]) / 100.0
    err = 0.5 * (np.array([float(r[3]) for r in rows]) - np.array([float(r[4]) for r in rows])) / 100.0
    return wl, bw, dep, err


def read_bell(path):
    d = np.loadtxt(path, skiprows=1)
    return d[:, 0], d[:, 1], d[:, 2], d[:, 3]


def read_chubb(path):
    d = np.loadtxt(path, skiprows=1)
    return d[:, 0], np.full(len(d), np.nan), d[:, 5], d[:, 6]


def read_radica(path):
    rows = [ln.split(",") for ln in open(path) if ln.strip() and ln[0] != "#" and not ln.startswith("wave")]
    d = np.array([[float(x) for x in r[:4]] for r in rows])
    return d[:, 0], 2 * d[:, 1], d[:, 2] * 1e-6, d[:, 3] * 1e-6


READERS = {"tbl": read_tbl, "bell": read_bell, "chubb": read_chubb, "radica": read_radica}


def edges(wl, bw):
    """Bin edges: half the published full width, else halfway to each neighbour (mirrored at the ends)."""
    if np.all(np.isfinite(bw)):
        ratio = float(np.median(bw[1:] / np.diff(wl)))
        if abs(ratio - 0.5) < 0.05:  # the column holds the half width (bins touch)
            bw = 2 * bw
        elif abs(ratio - 1.0) > 0.05:
            raise ValueError(f"width/spacing {ratio:.3f}, neither full nor half width")
        return wl - bw / 2, wl + bw / 2
    mid = 0.5 * (wl[1:] + wl[:-1])
    return np.concatenate([[2 * wl[0] - mid[0]], mid]), np.concatenate([mid, [2 * wl[-1] - mid[-1]]])


class NotAccepted(Exception):
    """An in-house spectrum that may not enter a fit; the message says why."""


def driver_revision():
    """The reduction driver's current Stage 1-3 revision, read from the driver so that it is set in one place."""
    spec = importlib.util.spec_from_file_location("reduction_driver", DRIVER / "reduce.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.STAGE3_REVISION


def reference_files():
    """Every published spectrum the pass bar compares with (the pub_file entries of the driver's targets.toml)."""
    found = set()

    def walk(node):
        for key, value in node.items():
            if isinstance(value, dict):
                walk(value)
            elif key == "pub_file":
                found.add((PAPER / value).resolve())

    walk(tomllib.loads((DRIVER / "targets.toml").read_text()))
    return found


def inhouse_path(planet, stem):
    """The accepted in-house spectrum of one product. Raise NotAccepted when it is missing, failed or stale."""
    name = f"{stem}_R100.csv"
    path = REDUCED / planet / "spectrum" / name
    record = REDUCED / planet / "compare.json"
    if not path.exists() or not record.exists():
        raise NotAccepted(f"{planet} {name}: not reduced")
    rec = json.loads(record.read_text())
    if name not in rec.get("science_files", []):
        raise NotAccepted(f"{planet} {name}: not in the science files of {record.name}")
    if rec.get("pass_all") is not True:
        raise NotAccepted(f"{planet} {name}: its comparison with the published spectrum did not pass")
    if rec.get("stage3_revision") != driver_revision():
        raise NotAccepted(f"{planet} {name}: reduced under Stage 1-3 revision {rec.get('stage3_revision')}, the driver "
                          f"is at {driver_revision()}: reduce it again")
    return path


def load(src):
    """Return wl, lo, hi, depth, depth error of one source, sorted by wavelength."""
    kind = src[0]
    if kind in ("csv", "inhouse"):  # the product format: Rp/Rs with a lower and an upper error
        path = REPO / src[1] if kind == "csv" else inhouse_path(*src[1].split("/"))
        d = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1))
        d = d[np.argsort(d[:, 1])]
        r, e = d[:, 4], 0.5 * (d[:, 5] + d[:, 6])  # the two errors averaged, as the retrieval reads them
        out = d[:, 1], d[:, 2], d[:, 3], r**2, 2 * r * e
    else:
        wl, bw, dep, err = READERS[kind](RAW / src[1])
        sel = (wl >= src[2]) & (wl <= src[3])
        o = np.argsort(wl[sel])
        wl, bw, dep, err = (x[sel][o][: src[4]] for x in (wl, bw, dep, err))
        out = wl, *edges(wl, bw), dep, err
    if not np.all((out[3] > 0) & (out[4] > 0)):
        raise ValueError(f"{src}: non-positive depth or error")
    return out


def list_outliers(group, d):
    """Name the single bins far from their neighbours. They stay in the fit: an outlier bin is never dropped."""
    wl, _, _, dep, err = d
    notes = []
    for i in range(wl.size):
        nb = [j for j in range(max(0, i - OUTLIER_HALF_WINDOW), min(wl.size, i + OUTLIER_HALF_WINDOW + 1)) if j != i]
        if abs(dep[i] - np.median(dep[nb])) > OUTLIER_SIGMA * err[i]:
            notes.append(f"{group} bin at {wl[i]:.4f} um is more than {OUTLIER_SIGMA:.0f} sigma from its neighbours (kept)")
    return notes


def mode_of(group):
    return re.sub(r"_v\d+$", "", group)


def shared(products, others):
    """For each product, the bins that share more than EDGE_TOL of wavelength with a bin of `others`."""
    o_lo = np.concatenate([d[2][1] for d in others])
    o_hi = np.concatenate([d[2][2] for d in others])
    return [(np.minimum(d[2][2][:, None], o_hi) - np.maximum(d[2][1][:, None], o_lo) > EDGE_TOL).any(axis=1)
            for d in products]


def overlap_rule(data):
    """Where bins of two modes overlap, keep the mode with the smaller error per unit wavelength; cut the other's.

    A pair of modes has one winner. Its error is the median of sigma sqrt(bin width) over the bins that share
    wavelength with the other mode, pooled over the mode's visits, so modes at different resolutions compare
    fairly. Every bin of the loser that shares wavelength with a bin of the winner is cut; a bin in a gap of the
    winner's coverage stays. Returns the cuts made, for the spec header.
    """
    cuts = []
    modes = sorted({mode_of(d[0]) for d in data})
    for i, a in enumerate(modes):
        for b in modes[i + 1:]:
            A = [d for d in data if mode_of(d[0]) == a and d[2][0].size]
            B = [d for d in data if mode_of(d[0]) == b and d[2][0].size]
            if not A or not B:
                continue
            in_a, in_b = shared(A, B), shared(B, A)
            if not any(m.any() for m in in_a):
                continue

            def metric(ds, masks):
                return np.median(np.concatenate([d[2][4][m] * np.sqrt(d[2][2][m] - d[2][1][m])
                                                 for d, m in zip(ds, masks)]))

            win, lose, masks = (a, B, in_b) if metric(A, in_a) <= metric(B, in_b) else (b, A, in_a)
            gone = np.concatenate([d[2][0][m] for d, m in zip(lose, masks)])
            for d, m in zip(lose, masks):
                d[2] = tuple(x[np.logical_not(m)] for x in d[2])
            cuts.append(f"{mode_of(lose[0][0])} cut over {gone.min():.2f}-{gone.max():.2f} um ({gone.size} bins), "
                        f"where {win} has the smaller error per unit wavelength")
    return cuts


def csv_text(wl, lo, hi, dep, err):
    r = np.sqrt(dep)
    e = err / (2 * r)
    rows = [f"{i},{row[0]:.10g},{row[1]:.10g},{row[2]:.10g},{row[3]:.10g},{row[4]:.10g},{row[4]:.10g}\n"
            for i, row in enumerate(zip(wl, lo, hi, r, e))]
    return HEADER + "".join(rows)


def table(name, key):
    return {r[key]: r for r in csv.DictReader(open(TABLES / name))}


def config_text(p, case_dir, rp_1bar, r_mbar, s, mp_g, a_au, sflux_rel, uv_note, teq):
    t = (HERE / "vulcan_template.yaml").read_text()
    head = (f"# VULCAN3 configuration ({p['label']}), the sulfur survey's chemistry baseline: the WASP-107b case's\n"
            "# chemistry settings with this planet's numbers, at the 10000-step cap, on the 100 bar to 1e-8 bar grid.\n"
            "# Paths resolve against the working directory: run from the vulcan-retrieval root.\n"
            f"# System: NASA Exoplanet Archive composite host (R* {s['rstar']:.4g} R_Sun, Teff {s['teff']:.0f} K); the most "
            f"precise archive\n# a/R* ({s['ars']:.4g}, {s['ars_ref']}) and mass ({s['mp_mj']:.4g} M_J, {s['mass_ref']}); a = "
            f"{a_au:.5f} AU, Teq = Teff / sqrt(2 a/R*) = {teq:.0f} K. gs = G Mp / Rp^2.\n")
    t = head + "# ====== Setting up the elements" + t.split("# ====== Setting up the elements", 1)[1]
    stem = f"{p['case']}_survey"
    subs = [
        (r"^atm_file: .*$", f"atm_file: {case_dir}/atm_{stem}.txt"),
        (r"^# MUSCLES .*$", f"# {uv_note}"),
        (r"^sflux_file: .*$", f"sflux_file: {sflux_rel}"),
        (r"^vul_ini: output/\S+", f"vul_ini: output/{stem}-nominal.vul"),
        (r"^out_name: \S+", f"out_name: {stem}.vul"),
        (r"^r_star: \S+ ", f"r_star: {s['rstar']} "),
        (r"^# Rp: the radius at 1 bar.*\n# Rp/Rs .*$",
         f"# Rp: the radius at 1 bar, hydrostatic below the 1 mbar transit radius ({r_mbar:.4e} cm,\n"
         f"# Rp/Rs {r_mbar / (s['rstar'] * RSUN):.5f}) on the nominal profile"),
        (r"^Rp: .*$", f"Rp: {rp_1bar:.4e}"),
        (r"^Mp: .*$", f"Mp: {mp_g:.5e}"),
        (r"^orbit_radius: .*?  #", f"orbit_radius: {a_au:.5f}  #"),
    ]
    for pat, rep in subs:
        t, n = re.subn(pat, rep, t, count=1, flags=re.M)
        if n != 1:
            raise ValueError(f"vulcan template line not found: {pat}")
    return t


def setkey(t, key, text):
    t, n = re.subn(rf"^  {key}: .*$", f"  {key}: {text}", t, count=1, flags=re.M)
    if n != 1:
        raise ValueError(f"spec template key not found: {key}")
    return t


def insert_after(t, key, lines):
    m = re.search(rf"^  {key}: .*\n", t, flags=re.M)
    return t[: m.end()] + "".join(f"  {ln}\n" for ln in lines) + t[m.end():]


def spec_text(p, f):
    t = (HERE / "spec_template.yaml").read_text()
    head = "\n".join(f"# {ln}" for ln in f["header"]) + f"\n#\n#   python tools/submit.py runs/survey/{p['spec']}.yaml [--dry-run]\n\n"
    t = head + "runtime:" + t.split("runtime:", 1)[1]
    prod = "{" + ", ".join(f"{g}: [{', '.join(v)}]" for g, v in f["products"].items()) + "}"
    s = f["sys"]
    t = setkey(t, "run_label", p["label"])
    t = setkey(t, "vulcan_cfg_name", f["cfg_rel"])
    t = setkey(t, "rp_cm", f"{f['rp_cm']:.6e}                # Rp/Rs {f['rp_cm'] / f['rstar_cm']:.5f} (median depth of the fitted bins)")
    t = setkey(t, "rstar_cm", f"{f['rstar_cm']:.6e}")
    t = setkey(t, "tp_gravity_cgs", f"{f['g']:.2f}                # G Mp / rp_cm^2, Mp {s['mp_mj']:.4g} M_J ({s['mass_ref']})")
    t = setkey(t, "obs_dir", f["case_dir"])
    t = setkey(t, "obs_products", prod)
    t = setkey(t, "combo", f"[{', '.join(f['products'])}]")
    t = setkey(t, "offset_reference", f"{f['ref']}                 # the bluest group")
    t = setkey(t, "obs_wl_lo", f"{WL_LO:.2f}                        # um: the blue edge of every survey fit")
    t = setkey(t, "obs_wl_hi", f"{f['wl_hi']:.2f}")
    t = setkey(t, "nu_min", f"{f['nu_min']:.1f}                        # cm^-1 ({1e4 / f['nu_min']:.2f} um)")
    t = setkey(t, "prior_Tirr", f"[{0.4 * np.sqrt(2) * f['teq']:.1f}, {1.4 * np.sqrt(2) * f['teq']:.1f}]            # [0.4, 1.4] x sqrt(2) Teq (Teq {f['teq']:.0f} K), as the earlier survey files; inside the ranges of Fu, Mukherjee and Lothringer")
    t = setkey(t, "prior_lnM_sigma", f"{s['mass_frac_err']:.4f}             # the mass's fractional error (the mass is fixed: read by the mass check only)")
    t = setkey(t, "prior_Tint", "[100.0, 700.0]           # K: the WASP-39b fit is flat in likelihood from 250 K down to 100 K, and its cold solves certify there; the top is the hottest interiors Thorngren et al. 2019 predict (maintainer)")
    t = setkey(t, "prior_log10kappa", "[-4.0, 1.0]          # IR opacity, cm^2/g: the top a decade above the ~1 cm^2/g the WASP-39b data prefer")
    t = setkey(t, "prior_log10gamma", "[-3.0, 0.3010299956639812]  # gamma 0.001-2, as the earlier survey files and the WASP-39b case; above 1 a mild upper inversion")
    t = setkey(t, "prior_lnKzz", f"[{LN(1e-2)!r}, {LN(1e3)!r}]  # constant Kzz 1e7-1e12 about 1e9 cm^2/s")
    t = setkey(t, "prior_lnR0", f"[{LN(0.8)!r}, {LN(1.2)!r}]  # +-20% in radius")
    t = setkey(t, "prior_offset_ppm", "[-600.0, 600.0]    # ppm, per group but the reference: measured JWST offsets reach 282-482 ppm")
    t = setkey(t, "c_o_prior_shape", "linear                 # uniform in C/O, as Ahrer et al. 2026")
    t = setkey(t, "stellar_contamination", "false                # no unocculted-spot term (Dubey et al. 2026; Ahrer et al. 2026)")
    t = setkey(t, "infer_cloud_fraction", "false          # one cloud over the whole limb")
    t = setkey(t, "cloud_model", "powerlaw_mie" if f["mie"] else "powerlaw")
    if f["mie"]:
        t = insert_after(t, "prior_cloud_alpha", [
            f"mie_species: {f['mie'][0]}                # {f['mie'][1]}",
            "mie_ln_sigma: 0.5                      # the log-normal width of Mullens et al. 2024",
            "prior_log10X_mie: [-11.0, 0.0]         # log10 mass fraction of the condensate, the range of Dubey et al. 2026",
            "prior_log10r_mie: [-3.0, 1.0]          # log10 median radius, um: the table's whole range",
        ])
    return t


def system(p, comp, mass, ars):
    """Host star from the composite table; the mass and a/R* each from the archive row that measured it most precisely."""
    c, m, a = comp[p["pl_name"]], mass[p["pl_name"]], ars[p["pl_name"]]
    return dict(rstar=float(c["st_rad"]), teff=float(c["st_teff"]), ars=float(a["ratdor"]), ars_ref=a["reference"],
                logg=float(c["st_logg"]),
                teff_err=0.5 * (float(c["st_tefferr1"]) - float(c["st_tefferr2"])),
                mp_mj=float(m["mass_mjup"]), mass_frac_err=float(m["frac_err"]), mass_ref=m["reference"])


def case_files(p, s, rp_cm, uvt):
    """The planet's atmosphere, UV and vulcan3 files by the survey's rules: ({repo path: text}, cfg_rel, g, teq)."""
    case_dir = f"data/survey/{p['case']}"
    rstar_cm, mp_g = s["rstar"] * RSUN, s["mp_mj"] * MJUP
    a_au = s["ars"] * rstar_cm / AU
    teq = s["teff"] / np.sqrt(2 * s["ars"])
    g = nominal.G * mp_g / rp_cm**2
    u = uvt[p["host"]]
    sflux_rel = f"{case_dir}/sflux_{p['case']}_survey.txt"
    own = "the host's own spectrum" if u["own_or_nearest"] == "own" else f"the MUSCLES star nearest the host's Teff ({u['muscles_teff_K']} K)"
    uv_note = f"MUSCLES {u['muscles_star']}, {own}, scaled to sigma Teff^4 of the host with a blackbody tail"
    cfg_rel = f"{case_dir}/{p['case']}_survey.yaml"
    files = {
        f"{case_dir}/atm_{p['case']}_survey.txt": nominal.atm_text(g, teq),
        sflux_rel: uv.muscles_text(u["file_path"], s["teff"]),
        cfg_rel: config_text(p, case_dir, nominal.radius_1bar(rp_cm, mp_g, teq), rp_cm, s, mp_g, a_au, sflux_rel,
                             uv_note, teq),
    }
    return files, cfg_rel, g, teq


def build(p, comp, mass, ars, uvt):
    """Build one case. Return the reasons it is refused (nothing is written then), or an empty list."""
    case_dir = f"data/survey/{p['case']}"
    references = reference_files()
    data, refused, empty = [], [], []
    for group, visit, name, src in p["products"]:
        if (REPO / case_dir / name).resolve() in references:
            refused.append(f"{p['label']} {name}: this file is the pass bar's published reference (targets.toml); move "
                           f"the reference before building")
            continue
        try:
            d = load(src)
        except NotAccepted as reason:
            refused.append(str(reason))
            continue
        wl, lo, hi = d[:3]
        if mode_of(group) == "MIRI":
            sel = (lo >= WL_LO_MIRI - EDGE_TOL) & (hi <= WL_HI_MIRI + EDGE_TOL)
        else:
            sel = (wl >= WL_LO) & (wl <= WL_HI)
        if not sel.any():
            empty.append(f"{name} has no bin inside the fit window and is not used")
            continue
        data.append([group, visit, tuple(x[sel] for x in d), name])
    if refused:
        return refused
    cuts = empty + overlap_rule(data)
    data = [d for d in data if d[2][0].size]
    if not data:
        raise ValueError(f"{p['label']}: no bin is left to fit")
    for group, _, d, name in data:
        if d[0].size < MIN_BINS:
            raise ValueError(f"{p['label']} {name}: {d[0].size} bin is left after the cuts, and the retrieval reads a "
                             f"product of {MIN_BINS} or more")
        cuts += list_outliers(group, d)
    s = system(p, comp, mass, ars)
    files, products = {}, {}
    for group, _, d, name in data:
        files[f"{case_dir}/{name}"] = csv_text(*d)
        products.setdefault(group, []).append(name)
    ref = min(data, key=lambda d: d[2][0].min())[0]
    wl_all = np.concatenate([d[2][0] for d in data])
    dep_all = np.concatenate([d[2][3] for d in data])
    rstar_cm = s["rstar"] * RSUN
    rp_cm = float(np.sqrt(np.median(dep_all)) * rstar_cm)
    more, cfg_rel, g, teq = case_files(p, s, rp_cm, uvt)
    files.update(more)
    miri = "MIRI" in products
    mie = p["mie"] if miri else None  # the Mie cloud is for the 10 um silicate band: no MIRI bin, no Mie cloud
    if p["mie"] and not miri:
        cuts.append("No MIRI bin is fitted, so the Mie cloud is off")
    header = [f"{p['label']}: groups {', '.join(products)}, {wl_all.min():.2f}-{wl_all.max():.2f} um, under the power-law cloud"
              + (f" plus {mie[0]} Mie." if mie else "."),
              "NIRSpec and NIRCam from the in-house Eureka! R100 reduction; NIRISS SOSS and MIRI LRS as published.",
              *cuts, "Generated by the survey builder; the rules are in the survey's docs/methods.md."]
    f = dict(header=header, products=products, sys=s, cfg_rel=cfg_rel, rp_cm=rp_cm, rstar_cm=rstar_cm, g=g, mie=mie,
             case_dir=case_dir, ref=ref, wl_hi=WL_HI_MIRI if miri else WL_HI, nu_min=826.0 if miri else 1900.0, teq=teq)
    files[f"runs/survey/{p['spec']}.yaml"] = spec_text(p, f)
    # Every file is rendered before the first is written, so a failure above leaves the case as it was.
    for rel, text in files.items():
        (REPO / rel).parent.mkdir(parents=True, exist_ok=True)
        (REPO / rel).write_text(text)
    print(f"{p['spec']}: {wl_all.size} bins {wl_all.min():.3f}-{wl_all.max():.3f} um, Teq {teq:.0f} K, ref {ref}, "
          f"cuts {len(cuts)}")
    return []


if __name__ == "__main__":
    want = sys.argv[1:]
    comp, mass, uvt = table("pscomppars.csv", "pl_name"), table("mass_most_precise.csv", "pl_name"), table("uv_assignment.csv", "host")
    ars = table("ars/ars_most_precise.csv", "pl_name")
    refused = []
    for p in PLANETS:
        if not want or p["case"] in want:
            refused += build(p, comp, mass, ars, uvt)
    if refused:
        print("NOT BUILT:\n  " + "\n  ".join(refused))
