"""Build every survey case: product spectra, vulcan3 config, atmosphere and UV files, and the run spec.

Run from this folder: python build_survey.py [case ...]. The planet table is planets.py; every rule applied here is in
the survey methodology document (scratch/survey_plan). A case whose in-house spectra are not reduced yet is refused by
name and skipped; the summary lists them.
"""
import csv
import re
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
RSUN, MJUP, AU = 6.957e10, 1.89813e30, 1.495978707e13
HEADER = ",wave,wave_low,wave_hig,rp/rs,rp/rs_err_low,rp/rs_err_hih\n"

WL_LO, WL_HI_MIRI, WL_HI = 1.02, 12.05, 5.25  # um: the fit window (blue edge for all; red edge by the RT band)
OUTLIER_SIGMA = 5.0  # a bin this many of its own errors from the median of its six neighbours is dropped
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


def read_zenodo(path):
    d = np.loadtxt(path)
    return d[:, 0], d[:, 1], d[:, 2], d[:, 3]


def read_chubb(path):
    d = np.loadtxt(path, skiprows=1)
    return d[:, 0], np.full(len(d), np.nan), d[:, 5], d[:, 6]


def read_radica(path):
    rows = [ln.split(",") for ln in open(path) if ln.strip() and ln[0] != "#" and not ln.startswith("wave")]
    d = np.array([[float(x) for x in r[:4]] for r in rows])
    return d[:, 0], 2 * d[:, 1], d[:, 2] * 1e-6, d[:, 3] * 1e-6


READERS = {"tbl": read_tbl, "zenodo": read_zenodo, "chubb": read_chubb, "radica": read_radica}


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


def load(src):
    """Return wl, lo, hi, depth, depth error of one source, sorted; None if an in-house spectrum is not reduced."""
    kind = src[0]
    if kind == "csv":
        d = np.loadtxt(REPO / src[1], delimiter=",", skiprows=1)
        return d[:, 1], d[:, 2], d[:, 3], d[:, 4] ** 2, 2 * d[:, 4] * d[:, 5]
    if kind == "inhouse":
        path = REDUCED / src[1].split("/")[0] / "spectra" / f"{src[1].split('/')[1]}.txt"
        if not path.exists():
            return None
        wl, bw, dep, err = read_zenodo(path)
        keep = None
    elif kind == "zenodo":
        wl, bw, dep, err = read_zenodo(RAW / src[1])
        keep = None
    else:
        wl, bw, dep, err = READERS[kind](RAW / src[1])
        sel = (wl >= src[2]) & (wl <= src[3])
        keep = src[4]
        wl, bw, dep, err = wl[sel], bw[sel], dep[sel], err[sel]
    o = np.argsort(wl)
    wl, bw, dep, err = wl[o], bw[o], dep[o], err[o]
    if keep is not None:
        wl, bw, dep, err = wl[:keep], bw[:keep], dep[:keep], err[:keep]
    lo, hi = edges(wl, bw)
    if not np.all((dep > 0) & (err > 0)):
        raise ValueError(f"{src}: non-positive depth or error")
    return wl, lo, hi, dep, err


def drop_outliers(group, d):
    """Drop single bins far from their neighbours: no R~100 feature is one bin wide at many sigma."""
    wl, lo, hi, dep, err = d
    keep = np.ones(wl.size, bool)
    for i in range(wl.size):
        nb = [j for j in range(max(0, i - OUTLIER_HALF_WINDOW), min(wl.size, i + OUTLIER_HALF_WINDOW + 1)) if j != i]
        keep[i] = abs(dep[i] - np.median(dep[nb])) <= OUTLIER_SIGMA * err[i]
    notes = [f"{group} bin at {w:.4f} um dropped: more than {OUTLIER_SIGMA:.0f} sigma from its neighbours"
             for w in wl[np.logical_not(keep)]]
    return tuple(x[keep] for x in d), notes


def mode_of(group):
    return re.sub(r"_v\d+$", "", group)


def overlap_rule(data):
    """Over a range two modes share, keep the mode with the smaller error per unit wavelength; cut the other there.

    The error is sigma sqrt(bin width), so modes at different resolutions compare fairly; the median runs over the
    bins inside the shared range, pooled over a mode's visits. Returns the cuts made, for the spec header.
    """
    cuts = []
    modes = sorted({mode_of(g) for g, *_ in data})
    for i, a in enumerate(modes):
        for b in modes[i + 1:]:
            A = [d for d in data if mode_of(d[0]) == a]
            B = [d for d in data if mode_of(d[0]) == b]
            a_lo, a_hi = min(d[2][1].min() for d in A), max(d[2][2].max() for d in A)
            b_lo, b_hi = min(d[2][1].min() for d in B), max(d[2][2].max() for d in B)
            lo, hi = max(a_lo, b_lo), min(a_hi, b_hi)
            if lo >= hi:
                continue

            def metric(ds):
                v = []
                for d in ds:
                    w, bl, bh, _, e = d[2]
                    sel = (w >= lo) & (w <= hi)
                    v += list(e[sel] * np.sqrt(bh[sel] - bl[sel]))
                return np.median(v) if v else np.inf

            ma, mb = metric(A), metric(B)
            win, lose, w_lo, w_hi = (a, B, a_lo, a_hi) if ma <= mb else (b, A, b_lo, b_hi)
            n = 0
            for d in lose:
                w = d[2][0]
                cut = (w >= w_lo) & (w <= w_hi)
                n += int(cut.sum())
                d[2] = tuple(x[np.logical_not(cut)] for x in d[2])
            cuts.append(f"{mode_of(lose[0][0])} cut over {w_lo:.2f}-{w_hi:.2f} um ({n} bins), where {win} has the "
                        f"smaller error")
    return cuts


def write_csv(path, wl, lo, hi, dep, err):
    r = np.sqrt(dep)
    e = err / (2 * r)
    with open(path, "w") as f:
        f.write(HEADER)
        for i, row in enumerate(zip(wl, lo, hi, r, e)):
            f.write(f"{i},{row[0]:.10g},{row[1]:.10g},{row[2]:.10g},{row[3]:.10g},{row[4]:.10g},{row[4]:.10g}\n")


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
    t = setkey(t, "offset_reference", f"{f['ref']}                 # the bluest group of the homogeneous Eureka! reduction")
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
    t = setkey(t, "cloud_model", "powerlaw_mie" if p["mie"] else "powerlaw")
    if p["mie"]:
        t = insert_after(t, "prior_cloud_alpha", [
            f"mie_species: {p['mie'][0]}                # {p['mie'][1]}",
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


# The data keys an interim spec keeps from the planet's published-data spec until its in-house reduction exists
DATA_KEYS = ("obs_dir", "obs_products", "combo", "offset_reference", "obs_wl_lo", "obs_wl_hi", "nu_min", "obs_max_bin_R")


def write_case(p, s, rp_cm, uvt):
    """Write the planet's atmosphere, UV and vulcan3 files by the survey's rules; return (case_dir, cfg_rel, g, teq)."""
    case_dir = f"data/survey/{p['case']}"
    out = REPO / case_dir
    out.mkdir(parents=True, exist_ok=True)
    rstar_cm, mp_g = s["rstar"] * RSUN, s["mp_mj"] * MJUP
    a_au = s["ars"] * rstar_cm / AU
    teq = s["teff"] / np.sqrt(2 * s["ars"])
    g = nominal.G * mp_g / rp_cm**2
    (out / f"atm_{p['case']}_survey.txt").write_text(nominal.atm_text(g, teq))
    u = uvt[p["host"]]
    sflux_rel = f"{case_dir}/sflux_{p['case']}_survey.txt"
    (REPO / sflux_rel).write_text(uv.muscles_text(u["file_path"], s["teff"]))
    own = "the host's own spectrum" if u["own_or_nearest"] == "own" else f"the MUSCLES star nearest the host's Teff ({u['muscles_teff_K']} K)"
    uv_note = f"MUSCLES {u['muscles_star']}, {own}, scaled to sigma Teff^4 of the host with a blackbody tail"
    cfg_rel = f"{case_dir}/{p['case']}_survey.yaml"
    (REPO / cfg_rel).write_text(config_text(p, case_dir, nominal.radius_1bar(rp_cm, mp_g, teq), rp_cm, s, mp_g, a_au,
                                            sflux_rel, uv_note, teq))
    return case_dir, cfg_rel, g, teq


def build_interim(p, comp, mass, ars, uvt):
    """Rebuild a planet whose in-house spectra are missing: the survey's model and chemistry on its published data."""
    old_path = REPO / f"runs/survey/{p['spec']}.yaml"
    if not old_path.exists():
        return False
    old = old_path.read_text()
    keep = {}
    for key in DATA_KEYS:
        m = re.search(rf"^  {key}: .*$", old, flags=re.M)
        if m is None:
            raise ValueError(f"{old_path.name}: data key {key} not found")
        keep[key] = m.group(0)
    s = system(p, comp, mass, ars)
    rstar_cm = s["rstar"] * RSUN
    old_rp = float(re.search(r"^  rp_cm: (\S+)", old, flags=re.M).group(1))
    old_rs = float(re.search(r"^  rstar_cm: (\S+)", old, flags=re.M).group(1))
    rp_cm = old_rp / old_rs * rstar_cm  # the published Rp/Rs on the survey's stellar radius
    case_dir, cfg_rel, g, teq = write_case(p, s, rp_cm, uvt)
    header = [f"{p['label']}: INTERIM, on its published spectra until the homogeneous in-house reduction exists; the survey's "
              "model, priors and chemistry.", "Generated by the survey builder; the rules are in the survey methodology document."]
    f = dict(header=header, products={"X": ["x.csv"]}, sys=s, cfg_rel=cfg_rel, rp_cm=rp_cm, rstar_cm=rstar_cm, g=g,
             case_dir=case_dir, ref="X", wl_hi=WL_HI, nu_min=1900.0, teq=teq)
    t = spec_text(p, f)
    for key, line in keep.items():
        t, n = re.subn(rf"^  {key}: .*$", lambda _m, line=line: line, t, count=1, flags=re.M)
        if n != 1:
            raise ValueError(f"spec template key not found: {key}")
    t = setkey(t, "rp_cm", f"{rp_cm:.6e}                # the published spec's Rp/Rs {old_rp / old_rs:.5f} on the survey's R*")
    old_path.write_text(t)
    print(f"{p['spec']}: INTERIM (published data), Teq {teq:.0f} K")
    return True


def build(p, comp, mass, ars, uvt):
    data, missing, outliers = [], [], []
    for group, visit, name, src in p["products"]:
        d = load(src)
        if d is None:
            missing.append(f"{p['label']} {group} ({src[1]})")
            continue
        wl = d[0]
        hi_cut = WL_HI_MIRI if any(g == "MIRI" for g, *_ in p["products"]) else WL_HI
        sel = (wl >= WL_LO) & (wl <= hi_cut)
        d, notes = drop_outliers(group, tuple(x[sel] for x in d))
        outliers += notes
        data.append([group, visit, d, name, src[0]])
    if missing:
        return [] if build_interim(p, comp, mass, ars, uvt) else missing
    cuts = outliers + overlap_rule(data)
    s = system(p, comp, mass, ars)
    case_dir = f"data/survey/{p['case']}"
    out = REPO / case_dir
    out.mkdir(parents=True, exist_ok=True)
    products, visits = {}, {}
    for group, visit, (wl, lo, hi, dep, err), name, _ in data:
        if wl.size == 0:
            continue
        write_csv(out / name, wl, lo, hi, dep, err)
        products.setdefault(group, []).append(name)
        visits.setdefault(visit, set()).add(group)
    homog = [d for d in data if d[4] in ("inhouse", "zenodo") and d[2][0].size]
    ref = min(homog, key=lambda d: d[2][0].min())[0]
    wl_all = np.concatenate([d[2][0] for d in data])
    dep_all = np.concatenate([d[2][3] for d in data])
    rstar_cm = s["rstar"] * RSUN
    rp_cm = float(np.sqrt(np.median(dep_all)) * rstar_cm)
    case_dir, cfg_rel, g, teq = write_case(p, s, rp_cm, uvt)
    miri = "MIRI" in products
    header = [f"{p['label']}: groups {', '.join(products)}, {wl_all.min():.2f}-{wl_all.max():.2f} um, under the power-law cloud"
              + (f" plus {p['mie'][0]} Mie." if p["mie"] else "."),
              "NIRSpec and NIRCam from the homogeneous Eureka! R100 reduction; NIRISS SOSS and MIRI LRS as published.",
              *cuts, "Generated by the survey builder; the rules are in the survey methodology document."]
    f = dict(header=header, products=products, sys=s, cfg_rel=cfg_rel, rp_cm=rp_cm, rstar_cm=rstar_cm, g=g,
             case_dir=case_dir, ref=ref, wl_hi=WL_HI_MIRI if miri else WL_HI, nu_min=826.0 if miri else 1900.0, teq=teq)
    (REPO / f"runs/survey/{p['spec']}.yaml").write_text(spec_text(p, f))
    print(f"{p['spec']}: {wl_all.size} bins {wl_all.min():.3f}-{wl_all.max():.3f} um, Teq {teq:.0f} K, ref {ref}, "
          f"cuts {len(cuts)}")
    return []


if __name__ == "__main__":
    want = sys.argv[1:]
    comp, mass, uvt = table("pscomppars.csv", "pl_name"), table("mass_most_precise.csv", "pl_name"), table("uv_assignment.csv", "host")
    ars = table("ars/ars_most_precise.csv", "pl_name")
    missing = []
    for p in PLANETS:
        if not want or p["case"] in want:
            missing += build(p, comp, mass, ars, uvt)
    if missing:
        print("NOT BUILT, in-house spectra missing:\n  " + "\n  ".join(missing))
