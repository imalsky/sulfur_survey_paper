"""Robustness of one NIRCam visit's science spectrum to one-at-a-time alternative reduction choices.
usage: run_visit.py TARGET   (writes out/<TARGET>_*.csv, out/<TARGET>.log)
Every alternative: white-light LSQ refit under the alternative (orbit = production + (alt LSQ - base LSQ)), then every
channel refit at that orbit. Deltas are alt LSQ depth minus base LSQ depth; sigma is the production per-bin error."""
import sys
import glob
import time
import h5py
import numpy as np
import pandas as pd
import rob

T = sys.argv[1]
R1FIX = len(sys.argv) > 2 and sys.argv[2] == "r1fix"
SUF = "_r1fix" if R1FIX else ""
OUT = rob.Path(__file__).parent / "out"
OUT.mkdir(exist_ok=True)
d = rob.load_visit(T)
cfg = d["cfg"]
nch = len(d["wave"])
dprod, eprod = rob.production(d)
PER = d["orbit"]["per"]
dt_s = float(np.median(np.diff(d["time"])) * 86400)
TRIM_STEP_S = 900.0
STAGGER_MAX_DT = 250.0
log = open(OUT / f"{T}{SUF}.log", "w")


def P(*a):
    print(*a, flush=True)
    print(*a, file=log, flush=True)


R1CH = None
if R1FIX:
    assert d["ramp"], "r1fix only for ramp visits"
    R1CH = np.zeros(nch)
    for f in glob.glob(str(rob.DATA / T / "nrcalong/Stage5_sci/chunk*/S5_*/ap*/S5_emcee_fitparams_ch*.csv")):
        tt = pd.read_csv(f).set_index("Parameter")
        R1CH[int(f.rsplit("_ch", 1)[1].split(".")[0])] = tt.loc["r1", "50th"]
    assert np.all(R1CH > 0)
    P("r1 fixed per channel at the production emcee median:", R1CH[:5].round(1), "...")
# --- partner (other filter of the same planet) for the joint white-light fit
partner = None
for t2, c2 in rob.targets_toml().items():
    if isinstance(c2, dict) and c2.get("planet") == cfg["planet"] and t2 != T and (rob.DATA / t2 / "nrcalong").exists() \
            and t2.startswith(cfg["planet"] + "_F"):
        partner = t2
dp = rob.load_visit(partner) if partner else None
P(f"{T}: {nch} bins, dt {dt_s:.2f} s, clips {d['clips']}, white clips {d['wclips']}, ramp {d['ramp']}, "
  f"partner {partner}, spot {len(d['spot_windows'])}, removed {d['removed']}")
if d["clips"] != d["wclips"]:
    P("NOTE: channel and white-light clips differ; alternatives edit each list separately")

# --- limb-darkening alternatives (differential on top of the production coefficients)
ld = np.load(rob.Path(__file__).parent / f"ld_{T}.npz")
LDALT = {}
if "mps1_tri" in ld:
    for key, name in [("mps1", "ld_mps1_nearest"), ("kurucz_tri", "ld_kurucz_tri"), ("mps2_tri", "ld_mps2_tri"),
                      ("stagger", "ld_stagger")]:
        if key in ld:
            diff = ld[key] - ld["mps1_tri"]
            LDALT[name] = (d["ld"] + diff[:-1], d["ldw"] + diff[-1])
    P("LD: max |production u - mps1_tri (no repairs)| per coefficient:",
      np.abs(d["ld"] - ld["mps1_tri"][:-1]).max(0).round(4))
P("LD alternatives available:", list(LDALT))
teff = cfg["teff"]
stagger_node = min([4500, 5000, 5500, 6000, 6500], key=lambda x: abs(x - teff))
stagger_ok = abs(stagger_node - teff) <= STAGGER_MAX_DT
nl4 = None
with h5py.File(glob.glob(str(rob.DATA / T / "nrcalong/Stage4_sci/S4_*/ap*/*LCData.h5"))[0]) as h:
    nl4 = (h["exotic-ld_nonlin_4para"][()].astype(float), h["exotic-ld_nonlin_4para_white"][()].astype(float))
nl4 = (nl4[0], nl4[1][0] if nl4[1].ndim == 2 else nl4[1])
LDALT["ld_nl4"] = nl4

# --- windows (spots, removed integrations) as integration ranges, and the trim clip
def windows():
    out = []
    for w in d["spot_windows"]:
        ins = np.flatnonzero((d["time"] >= w["start_bmjd"]) & (d["time"] <= w["end_bmjd"]))
        out.append((int(ins[0]), int(ins[-1]) + 1, "spot"))
    for e in d["removed"]:
        out.append((e["first_integration"], e["first_integration"] + e["n_removed"], "removed"))
    return out


WINS = windows()
for a, b, kind in WINS:
    if (a, b) not in d["clips"]:
        P(f"NOTE: {kind} window {(a, b)} not in manual_clip {d['clips']}")


def edit_clips(clips, mode, factor=0.3):
    """mode: 'trim_short' | 'trim_long' | 'unmask' | 'widen' applied to the trim clip or window clips."""
    new = []
    ntrim = int(round(TRIM_STEP_S / dt_s))
    wset = {(a, b) for a, b, _ in WINS}
    for a, b in clips:
        if a == 0 and mode.startswith("trim"):
            b2 = b - ntrim if mode == "trim_short" else b + ntrim
            if b2 < 1:
                raise ValueError("trim below 1 integration")
            new.append((0, b2))
        elif (a, b) in wset and mode == "unmask":
            continue
        elif (a, b) in wset and mode == "widen":
            pad = max(3, int(round(factor * (b - a))))
            new.append((max(0, a - pad), min(len(d["time"]), b + pad)))
        else:
            new.append((a, b))
    return new


# --- orbit starting points
def wvis(v, clips, S):
    """white-light visit dict for rob.white_fit under setting S."""
    return dict(time=v["time"], f=v["fw"], e=v["ew"], mask=v["mw"], clips=clips, u=S["uw"], orbit0=v["orbit"], per=v["orbit"]["per"],
                ramp_start=v["ramp_start"] if v["ramp_start"] else (1e-3, 30.0),
                rp0=float(np.sqrt(np.median(dprod) / 1e6)) if v is d else float(np.sqrt(np.median(rob.production(v)[0]) / 1e6)))


S0 = dict(clips=d["clips"], wclips=d["wclips"], base="lin", ramp=d["ramp"], u=d["ld"], uw=d["ldw"], ldfit=None,
          sigclip=None, orbit="refit")
RAMP_START = d["ramp_start"] if d["ramp_start"] else (1e-3, 30.0)


def white_orbit(S, fixed_ai=None):
    r = rob.white_fit_clip([wvis(d, S["wclips"], S)], sigclip=S["sigclip"], base=S["base"], ramp=S["ramp"], fixed_ai=fixed_ai)[0]
    return r


wbase = white_orbit(S0)
P(f"white base LSQ vs production: t0 {wbase['t0'] - d['orbit']['t0']:+.2e} d, a {wbase['a'] - d['orbit']['a']:+.4f}, "
  f"inc {wbase['inc'] - d['orbit']['inc']:+.4f}")


def orbit_from(w):
    o = d["orbit"]
    return dict(t0=o["t0"] + (w["t0"] - wbase["t0"]), a=o["a"] + (w["a"] - wbase["a"]), inc=o["inc"] + (w["inc"] - wbase["inc"]),
                per=PER)


# --- literature orbit
par = pd.read_csv(rob.PAPER / "records/planet_parameters/reduction_params.csv")
pname = cfg["planet"].replace("HD", "HD ").replace("WASP-", "WASP-").replace("GJ", "GJ ")
pname = pname[:-1] + " b" if pname.endswith("b") else pname
row = par[par.pl_name.str.replace(" ", "") == cfg["planet"].replace(" ", "")]
LIT = (float(row.pl_ratdor.iloc[0]), float(row.pl_orbincl.iloc[0])) if len(row) else None
P("literature a/R*, inc (reduction_params.csv):", LIT, " production:", (d["orbit"]["a"], d["orbit"]["inc"]))

# --- the alternatives
ALTS = {}  # name -> (settings mods, kind)
for n in LDALT:
    ALTS[n] = ("ld", n)
ALTS["ld_free"] = ("ldfit", ("free",))
ALTS["ld_prior0.1"] = ("ldfit", ("prior", 0.1))
ALTS["ld_prior0.03"] = ("ldfit", ("prior", 0.03))
if LIT:
    ALTS["orbit_lit"] = ("orbit", "lit")
if partner:
    ALTS["orbit_joint"] = ("orbit", "joint")
ALTS["base_quad"] = ("base", dict(base="quad"))
if d["ramp"]:
    ALTS["base_noramp"] = ("base", dict(ramp=False))
    ALTS["base_quad_noramp"] = ("base", dict(base="quad", ramp=False))
else:
    ALTS["base_ramp"] = ("base", dict(ramp=True))
ALTS["trim_short"] = ("clip", "trim_short")
ALTS["trim_long"] = ("clip", "trim_long")
ALTS["clip_sigma4"] = ("sigclip", 4.0)
ALTS["clip_sigma3"] = ("sigclip", 3.0)
if any(k == "spot" for *_, k in WINS):
    ALTS["spot_unmasked"] = ("clip", "unmask_spot")
    ALTS["spot_wide"] = ("clip", "widen_spot")
if any(k == "removed" for *_, k in WINS):
    ALTS["removed_unmasked"] = ("clip", "unmask_removed")
    ALTS["removed_wide"] = ("clip", "widen_removed")


def edit_clips_kind(clips, mode):
    """Like edit_clips, restricted to windows of one kind for the unmask_/widen_ modes."""
    if mode.startswith(("unmask_", "widen_")):
        base, kind = mode.split("_")
        sel = {(a, b) for a, b, k in WINS if k == kind}
        out = []
        for a, b in clips:
            if (a, b) in sel and base == "unmask":
                continue
            if (a, b) in sel and base == "widen":
                pad = max(3, int(round(0.3 * (b - a))))
                out.append((max(0, a - pad), min(len(d["time"]), b + pad)))
            else:
                out.append((a, b))
        return out
    return edit_clips(clips, mode)


def run_channels(S, orbit, name):
    t0 = time.time()
    res = []
    for k in range(nch):
        r = rob.fit_channel(d["time"], d["flux"][k], d["err"][k], d["mask"][k], S["clips"], orbit, S["u"][k], base=S["base"],
                            ramp=RAMP_START if S["ramp"] else None, ldfit=S["ldfit"], rp0=float(np.sqrt(dprod[k] / 1e6)),
                            sigclip=S["sigclip"], r1fix=(R1CH[k] if (R1FIX and S["ramp"]) else None))
        res.append(r)
    dep = np.array([r["depth"] for r in res])
    err = np.array([r["derr"] for r in res])
    extra = dict(chi2=np.array([r["chi2"] for r in res]), n=np.array([r["n"] for r in res]), kpar=res[0]["k"],
                 n_bound=int(sum(r["at_bound"] for r in res)), nclip=int(np.sum([r["nclip"] for r in res])),
                 u_mean=np.mean([r["u"] for r in res], axis=0).round(3).tolist(), nmed=int(np.median([r["n"] for r in res])))
    P(f"  {name}: {time.time() - t0:.1f} s  " + str({k: v for k, v in extra.items() if k not in ("chi2", "n")}))
    return dep, err, extra


# base
base_dep, base_err, bx = run_channels(S0, d["orbit"], "base")
rb = (base_dep - dprod) / eprod
P(f"BASE check: LSQ - production depth: mean {np.mean(base_dep - dprod):+.2f} ppm, rms {np.sqrt(np.mean((base_dep - dprod) ** 2)):.2f} ppm "
  f"= {np.sqrt(np.mean(rb ** 2)):.3f} sigma, max {np.max(np.abs(base_dep - dprod)):.2f}; "
  f"median LSQ err / production err = {np.median(base_err) / np.median(eprod):.3f}; median prod sigma {np.median(eprod):.1f} ppm")

# pre-ingress baseline counts
t14 = cfg["t14_h"] / 24
tmid = d["orbit"]["t0"]
tmid = tmid + PER * np.round((np.median(d["time"]) - tmid) / PER)
for nm, cl in [("base", S0["clips"]), ("trim_long", edit_clips(S0["clips"], "trim_long"))]:
    kk = rob.keep_mask(len(d["time"]), cl) & np.isfinite(d["fw"])
    P(f"  pre-ingress integrations kept ({nm}): {int(np.sum(kk & (d['time'] < tmid - t14 / 2)))}, post-egress: "
      f"{int(np.sum(kk & (d['time'] > tmid + t14 / 2)))}, in transit {int(np.sum(kk & (np.abs(d['time'] - tmid) < t14 / 2)))}")

allres = {"base": (base_dep, base_err, bx)}
rows, deltas = [], []
BANDS = [(3.9, 4.6)] if d["wave"].min() > 3.7 else [(3.1, 3.6), (2.7, 3.1)]
sig = eprod
shape_info = {}
for name, (kind, arg) in ALTS.items():
    S = dict(S0)
    S["clips"] = list(S0["clips"]); S["wclips"] = list(S0["wclips"])
    note = ""
    try:
        if kind == "ld":
            S["u"], S["uw"] = LDALT[arg]
            orbit = orbit_from(white_orbit(S))
        elif kind == "ldfit":
            S["ldfit"] = arg
            orbit = dict(d["orbit"])
        elif kind == "orbit" and arg == "lit":
            w = white_orbit(S, fixed_ai=LIT)
            orbit = dict(t0=d["orbit"]["t0"] + (w["t0"] - wbase["t0"]), a=LIT[0], inc=LIT[1], per=PER)
        elif kind == "orbit" and arg == "joint":
            ps = dict(S0)
            pv = wvis(dp, dp["wclips"], dict(uw=dp["ldw"]))
            pv["orbit0"] = dp["orbit"]; pv["ramp_start"] = dp["ramp_start"] if dp["ramp_start"] else (1e-3, 30.0)
            # production bases of the partner's own white fit (separate) for the differential
            pw = rob.white_fit([pv], ramp=dp["ramp"])[0]
            jj = rob.white_fit([wvis(d, S["wclips"], S), pv], shared=True, ramp=d["ramp"] and dp["ramp"])
            if d["ramp"] != dp["ramp"]:
                note = "ramp differs between the pair; joint fit uses the ramp of neither"
                jj = rob.white_fit([wvis(d, S["wclips"], S), pv], shared=True, ramp=False)
                wb2 = rob.white_fit([wvis(d, S["wclips"], S)], ramp=False)[0]
                orbit = dict(t0=d["orbit"]["t0"] + (jj[0]["t0"] - wb2["t0"]), a=d["orbit"]["a"] + (jj[0]["a"] - wb2["a"]),
                             inc=d["orbit"]["inc"] + (jj[0]["inc"] - wb2["inc"]), per=PER)
            else:
                orbit = orbit_from(jj[0])
            P(f"  joint white fit: a {jj[0]['a']:.4f} inc {jj[0]['inc']:.4f}; separate a {wbase['a']:.4f} inc {wbase['inc']:.4f}"
              f" (partner separate a {pw['a']:.4f} inc {pw['inc']:.4f})")
        elif kind == "base":
            S.update(arg)
            orbit = orbit_from(white_orbit(S))
        elif kind == "clip":
            S["clips"] = edit_clips_kind(S0["clips"], arg)
            S["wclips"] = edit_clips_kind(S0["wclips"], arg)
            orbit = orbit_from(white_orbit(S))
        elif kind == "sigclip":
            S["sigclip"] = arg
            orbit = orbit_from(white_orbit(S))
        dep, err, ex = run_channels(S, orbit, name)
    except Exception as e:  # report and go on
        P(f"  {name}: FAILED {e!r}")
        continue
    allres[name] = (dep, err, ex)
    dl = dep - base_dep
    m = rob.shape_metrics(d["wave"], dl, sig, [(a, b) for a, b in BANDS])
    cnt = "yes"
    if name == "ld_stagger" and not stagger_ok:
        cnt = f"no (Stagger node {stagger_node} K vs star {teff} K)"
    m.update(visit=T, alternative=name, err_ratio_median=float(np.median(err) / np.median(base_err)),
             err_change_pct=100 * (float(np.median(err) / np.median(base_err)) - 1), counted=cnt, note=note,
             orbit_dt0_s=(orbit["t0"] - d["orbit"]["t0"]) * 86400, orbit_da=orbit["a"] - d["orbit"]["a"],
             orbit_dinc=orbit["inc"] - d["orbit"]["inc"], n_at_bound=ex["n_bound"], nclip=ex["nclip"], u_mean=str(ex["u_mean"]))
    if kind == "base":  # nested-model comparison with the base: scaled chi2 and BIC per channel
        bchi, bn = allres["base"][2]["chi2"], allres["base"][2]["n"]
        s2 = bchi / (bn - allres["base"][2]["kpar"])
        dchi = (bchi - ex["chi2"]) / s2  # > 0: the alternative fits better
        dbic = -dchi + (ex["kpar"] - allres["base"][2]["kpar"]) * np.log(bn)
        m.update(med_dchi2_scaled=float(np.median(dchi)), frac_pref_bic=float(np.mean(dbic < 0)), med_dbic=float(np.median(dbic)))
    if kind == "orbit" and arg == "lit":
        m.update(white_dchi2_over_chi2red=(w["chi2"] - wbase["chi2"]) / (wbase["chi2"] / (wbase["n"] - 6)))
    rows.append(m)
    for w_, dd_, e_ in zip(d["wave"], dl, sig):
        deltas.append(dict(wavelength_um=w_, delta_ppm=dd_, err_ppm=e_, alternative=name))
    P(f"  -> {name}: offset {m['offset_ppm']:+.1f} ppm, slope {m['slope_ppm_um']:+.1f} ppm/um (err {m['slope_err']:.1f}; band {m['slope_band_sig']:+.2f} sig_bin), "
      f"rms shape {m['rms_shape_sig']:.3f} sig_bin, curv {m['curv_band_sig']:+.2f}, contrast {m['contrast_sig']:+.2f} @ {m['contrast_center_um']:.2f}, "
      f"err {m['err_change_pct']:+.1f} %")
pd.DataFrame(deltas).to_csv(OUT / f"{T}{SUF}_delta.csv", index=False)
pd.DataFrame(rows).to_csv(OUT / f"{T}{SUF}_metrics.csv", index=False)
pd.DataFrame(dict(wavelength_um=d["wave"], prod_ppm=dprod, prod_err_ppm=eprod, base_lsq_ppm=base_dep, base_lsq_err_ppm=base_err,
                  **{f"{k}_ppm": v[0] for k, v in allres.items() if k != "base"},
                  **{f"{k}_err_ppm": v[1] for k, v in allres.items() if k != "base"})).to_csv(OUT / f"{T}{SUF}_depths.csv", index=False)
P("done")
