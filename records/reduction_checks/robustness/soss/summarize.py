"""Metrics and CSVs from alt_<target>.pkl and mask_<target>.pkl.
usage: summarize.py -> csv/<target>.csv (per-bin change per alternative), metrics.csv (one row per visit, order, alternative),
junction.csv (order 2 against order 1 at their junction)

Per alternative, against the least-squares refit of production (same code, production choices), weights w = 1/e_prod^2
(e_prod: the shipped per-bin depth error). Two selections of bins: 'all' (the whole order) and 'win' (the bins the retrieval
fits: order 1 only, >= 1.02 um, present in the survey copy of the spectrum; empty for order 2).
  offset   weighted mean change (ppm); not judged (the retrieval's per-group offsets absorb it)
  slope    weighted straight-line slope of the change (ppm/um); sig_slope = 1/sqrt(sum w (lam - mean)^2)
  S        peak-to-peak over the selection of the offset-removed weighted quadratic fit of the change, in units of the
           selection's median per-bin error: the slope-plus-curvature size
  F        largest |mean change inside a feature window - mean change outside| (offset removed) in median per-bin errors;
           windows blue < 1.0 um (whole order only), 1.30-1.50 um, 1.75-2.00 um
  p_S, p_F fraction of 400 random permutations of the per-bin normalised change (change - offset)/e_prod over the bins with
           S (F) at least as large: the chance level of a noise-like change; the null for alternatives that add a free
           parameter (a refit then changes every bin by noise)
  E        median over bins of err_alt/err_base - 1
  dchi2    median over channels of the base-scaled chi-square gain of the alternative (positive: alternative fits better),
           for alternatives fitted to the same integrations; the fit-quality annotation of orbit rows
"""
import glob
import os
import pickle

import numpy as np
import pandas as pd

import orbchi
import rb

PPM = 1e6
FEATURES = {"blue<1.0": (0.0, 1.0), "water1.30-1.50": (1.30, 1.50), "water1.75-2.00": (1.75, 2.00)}
SURVEY = {"HAT-P-12b": "hatp12b", "WASP-39b": "w39b", "WASP-166b": "w166b", "WASP-96b": "w96b", "TOI-1130b": "toi1130b",
          "WASP-107b": "w107b"}
FREEDOM = ("base_quad", "ld_prior0.1", "ld_prior0.2", "ld_free", "event_step")
NPERM = 2000
RNG = np.random.default_rng(20261221)


def window_mask(tgt, order, wave):
    if order != "order1":
        return np.zeros(wave.size, bool)
    sv = pd.read_csv(
        f"/home/imalsky/VULCAN_Project/vulcan-retrieval/data/survey/{SURVEY[tgt.replace('_SOSS', '')]}/SOSS_ORDER1_R100.csv",
        index_col=0)
    sw = sv["wave"].to_numpy()
    hit = np.array([np.min(np.abs(wave - x)) < 1e-6 for x in sw])
    assert hit.all(), f"{tgt}: survey bins {sw[np.logical_not(hit)]} are not on the in-house grid"
    m = np.array([np.min(np.abs(sw - x)) < 1e-6 for x in wave])
    assert m.sum() == len(sw), (tgt, int(m.sum()), len(sw))
    return m


def sf(x, d, e):
    """S and F (and slope terms) of the change d (ppm) at x (um) with errors e (ppm), offset removed."""
    w = 1 / e**2
    ebar = float(np.median(e))
    off = np.sum(w * d) / np.sum(w)
    xm = np.sum(w * x) / np.sum(w)
    sxx = np.sum(w * (x - xm) ** 2)
    half = 0.5 * (x.max() - x.min())
    xx = (x - 0.5 * (x.max() + x.min())) / half
    A = np.vstack([np.ones_like(xx), xx, xx**2]).T
    c = np.linalg.lstsq(A * np.sqrt(w)[:, None], d * np.sqrt(w), rcond=None)[0]
    g = np.linspace(-1, 1, 41)
    S = float(np.ptp(c[1] * g + c[2] * g**2) / ebar)
    dd = d - off
    F, Fname = 0.0, ""
    for nm, (a, b) in FEATURES.items():
        inn = (x >= a) & (x < b)
        if inn.sum() < 2 or (~inn).sum() < 2:
            continue
        f = abs(np.sum(w[inn] * dd[inn]) / np.sum(w[inn]) - np.sum(w[~inn] * dd[~inn]) / np.sum(w[~inn])) / ebar
        if f > F:
            F, Fname = float(f), nm
    slope = float(np.sum(w * (x - xm) * (d - off)) / sxx)
    return dict(offset=float(off), slope=slope, sig_slope=float(1 / np.sqrt(sxx)), S=S, F=F, F_window=Fname,
                resid_rms=float(np.sqrt(np.mean(((d - A @ c) / e) ** 2))), ebar=ebar)


def metrics(x, d, e, null=False):
    out = sf(x, d, e)
    out["tilt"] = float(abs(out["slope"]) * (x.max() - x.min()) / out["ebar"])
    if null:
        z = (d - out["offset"]) / e
        S = np.empty(NPERM)
        F = np.empty(NPERM)
        for k in range(NPERM):
            r = sf(x, RNG.permutation(z) * e, e)
            S[k], F[k] = r["S"], r["F"]
        out["p_S"] = float(np.mean(S >= out["S"]))
        out["p_F"] = float(np.mean(F >= out["F"]))
        out["S95"], out["F95"] = float(np.quantile(S, 0.95)), float(np.quantile(F, 0.95))
    return out


rows, bins, jun = [], [], []
for f in sorted(glob.glob(f"{rb.OUT}/alt_*.pkl")):
    tgt = f.split("alt_")[1].replace(".pkl", "")
    alts = pickle.load(open(f, "rb"))
    try:
        masks = pickle.load(open(f"{rb.OUT}/mask_{tgt}.pkl", "rb"))
    except FileNotFoundError:
        masks = {}
    for order, res in alts.items():
        v = rb.load(tgt, order)
        wave = v["wave"]
        e_prod = 2 * v["rp_prod"] * 0.5 * (v["rp_elo"] + v["rp_ehi"]) * PPM
        rp = v["rp_prod"]
        base = res["base"]
        win = window_mask(tgt, order, wave)
        allres = {k: x for k, x in res.items() if k not in ("base", "_meta", "no_s4_mask")}  # no-op (Stage 4 clipped points are NaN on disk); dropped
        allres.update(masks.get(order, {}))
        npb = 3 + len(v["steps_t"])
        for alt, r in allres.items():
            delta = (r["depth"] - base["depth"]) * PPM
            ok = np.isfinite(delta) & np.isfinite(r["err"])
            eratio = r["err"] / base["err"]
            freedom = alt.startswith(FREEDOM)
            m = dict(target=tgt, order=order, alt=alt, freedom=freedom, nbin=int(ok.sum()),
                     E=float(np.median(eratio[ok]) - 1), Emax=float(np.max(np.abs(eratio[ok] - 1))))
            m.update(metrics(wave[ok], delta[ok], e_prod[ok], null=True))
            ib = np.flatnonzero(ok)[np.argmax(np.abs(delta[ok]) / e_prod[ok])]
            m["max_bin_sig"] = float(abs(delta[ib]) / e_prod[ib])
            m["max_bin_um"] = float(wave[ib])
            m["max_bin_err_ratio"] = float(eratio[ib])
            m["s_ratio"] = float(np.median(r["s"][ok] / base["s"][ok]))
            dn = {"base_quad": 1, "base_const": -1, "ld_free": 2, "ld_prior0.1": 2, "ld_prior0.2": 2,
                  "event_none": -len(v["steps_t"]), "event_clip_nostep": -len(v["steps_t"]), "event_step240": 0}.get(
                alt, 1 if alt.startswith("event_step") else 0)
            if alt.startswith(("trim", "clip", "mask", "no_s4", "event_spot", "event_dip", "event_trim", "event_none",
                               "event_clip")):
                m["dchi2"] = np.nan
            else:
                dofb, dofa = base["n"] - npb, r["n"] - (npb + dn)
                m["dchi2"] = float(np.median((base["s"][ok] ** 2 * dofb[ok] - r["s"][ok] ** 2 * dofa[ok]) / base["s"][ok] ** 2))
            if alt.startswith("orbit_"):
                orbs = res["_meta"]["orbits"]
                c0, dof0 = orbchi.white_chi2(v, orbs["base"])
                c1, _ = orbchi.white_chi2(v, orbs[alt])
                m["white_dchi2"] = float((c1 - c0) / (c0 / dof0))  # alternative worse by this, in production scatter units
            ow = ok & win
            if ow.sum() > 10:
                wm = metrics(wave[ow], delta[ow], e_prod[ow], null=True)
                m.update({f"win_{k}": wm[k] for k in wm})
                m["win_E"] = float(np.median(eratio[ow]) - 1)
                iw = np.flatnonzero(ow)[np.argmax(np.abs(delta[ow]) / e_prod[ow])]
                m["win_max_bin_sig"] = float(abs(delta[iw]) / e_prod[iw])
                m["win_max_bin_um"] = float(wave[iw])
                m["win_max_bin_err_ratio"] = float(eratio[iw])
            rows.append(m)
            for k in range(len(wave)):
                bins.append(dict(target=tgt, order=order, wavelength_um=wave[k], alternative=alt, delta_ppm=delta[k],
                                 err_ppm=e_prod[k], err_alt_ppm=r["err"][k] * PPM, err_ratio=eratio[k],
                                 delta_rprs=delta[k] / PPM / (2 * rp[k]), in_retrieval_window=bool(win[k])))
    if "order2" in alts:
        v1, v2 = rb.load(tgt, "order1"), rb.load(tgt, "order2")
        e1 = 2 * v1["rp_prod"] * 0.5 * (v1["rp_elo"] + v1["rp_ehi"]) * PPM
        e2 = 2 * v2["rp_prod"] * 0.5 * (v2["rp_elo"] + v2["rp_ehi"]) * PPM
        b1, b2 = alts["order1"]["base"], alts["order2"]["base"]
        pool1, pool2 = dict(alts["order1"]), dict(alts["order2"])
        pool1.update(masks.get("order1", {}))
        pool2.update(masks.get("order2", {}))
        for alt in pool1:
            if alt in ("base", "_meta", "no_s4_mask") or alt not in pool2:
                continue
            d1 = (pool1[alt]["depth"] - b1["depth"]) * PPM
            d2 = (pool2[alt]["depth"] - b2["depth"]) * PPM
            n = 6
            w1, w2 = 1 / e1[:n] ** 2, 1 / e2[-n:] ** 2
            j = np.sum(w2 * d2[-n:]) / np.sum(w2) - np.sum(w1 * d1[:n]) / np.sum(w1)
            sj = np.sqrt(1 / np.sum(w1) + 1 / np.sum(w2))
            wa, wb = 1 / e1**2, 1 / e2**2
            off = np.sum(wb * d2) / np.sum(wb) - np.sum(wa * d1) / np.sum(wa)
            jun.append(dict(target=tgt, alt=alt, junction_shift_ppm=float(j), junction_sigma_ppm=float(sj),
                            junction_in_sigma=float(j / sj), order_offset_diff_ppm=float(off),
                            order_offset_diff_in_ebar=float(off / np.median(e1))))
M = pd.DataFrame(rows)
M.to_csv(f"{rb.OUT}/metrics.csv", index=False)
pd.DataFrame(jun).to_csv(f"{rb.OUT}/junction.csv", index=False)
B = pd.DataFrame(bins)
os.makedirs(f"{rb.OUT}/csv", exist_ok=True)
for tgt, g in B.groupby("target"):
    g.drop(columns="target").to_csv(f"{rb.OUT}/csv/{tgt}.csv", index=False, float_format="%.6g")
print(M.shape, B.shape)
