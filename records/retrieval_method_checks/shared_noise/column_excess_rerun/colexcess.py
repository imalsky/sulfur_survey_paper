"""Column excess of one NIRCam visit from one Stage 3 run: the method of column_excess/size.py (method A), plus two noise
estimates that fit light curves whose row noise is partly removed (B, C), the neighbour covariance and even/odd columns.

usage: colexcess.py VISIT RUN       RUN = old | new | oldnpz   (old: earliest Stage 3 folder, new: latest, oldnpz: the saved
col_*.npz / col444_*.npz of 22 Dec made from the old Stage 3)
Writes out/VISIT_RUN.json and out/VISIT_RUN.npz. The model, filter, clipping and high-pass are those of size.py / cl.py / lib.py.
"""
import ast, glob, json, re, sys
from types import SimpleNamespace
import batman, h5py, numpy as np

DATA = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
OLDX = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/excess/"
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/differences/column_error/out/"
HPN = 20


def settings(visit):
    chunk = f"{DATA}/{visit}/ecf/nrcalong/s5_sci/chunk00"
    epf = {}
    for line in open(glob.glob(chunk + "/*.epf")[0]):
        s = line.split("#")[0].split()
        if len(s) >= 2:
            epf[s[0]] = s[1]
    ecf = open(glob.glob(chunk + "/*.ecf")[0]).read()
    m = re.search(r"(?m)^manual_clip\s+(\[.*?\]\])", ecf)
    return epf, ast.literal_eval(m.group(1)) if m else []


def hp_gain(n):
    k = np.arange(-n, n + 1); A = np.stack([k**0, k, k**2], 1); c = np.linalg.pinv(A)[0]
    return c


def hp(v, n):
    """High-pass along axis 0: subtract a running quadratic of +-n points (colscale.hp, vectorised over columns)."""
    c = hp_gain(n)
    p = np.pad(v, [(n, n)] + [(0, 0)] * (v.ndim - 1), mode="reflect", reflect_type="odd")
    from scipy.signal import fftconvolve
    sm = np.apply_along_axis(lambda a: np.convolve(a, c[::-1], "valid"), 0, p)
    return v - sm


def white_gain(n):
    I = np.zeros(2001); I[1000] = 1.0
    return float((hp(I, n) ** 2).sum())


def transit(d, depth):
    p = batman.TransitParams(); e = d.epf
    p.t0, p.per, p.a, p.inc = (float(e[k]) for k in ("t0", "per", "a", "inc"))
    p.ecc, p.w, p.limb_dark, p.u = 0.0, 90.0, "quadratic", list(d.ld0)
    p.rp = np.sqrt(depth)
    return batman.TransitModel(p, d.t_int.ravel()).light_curve(p).reshape(d.t_int.shape).mean(axis=1)


def filt(d, depth):
    f0 = transit(d, depth); g = (transit(d, depth + 1e-5) - f0) / 1e-5
    c = [g, f0, f0 * (d.t - d.t.mean())] + ([f0 * np.exp(-d.r1 * (d.t - d.t0start))] if d.r1 else [])
    P = np.linalg.pinv(np.stack(c, 1))[0]
    return P, f0


def build(visit, run):
    """Return a namespace like the col_*.npz of the old scripts, from a Stage 3 folder (or the saved npz)."""
    epf, clips = settings(visit)
    mode = visit.split("_")[1]
    p = visit.split("_")[0]
    if run == "oldnpz":
        z = np.load(OLDX + ("col_" if mode == "F322W2" else "col444_") + p + ".npz")
        d = SimpleNamespace(**{k: z[k] for k in z})
        d.epf, d.clips = epf, clips
        return d
    folders = sorted(glob.glob(f"{DATA}/{visit}/nrcalong/Stage3/S3_*"))
    folder = folders[0] if run == "old" else folders[-1]
    h = h5py.File(glob.glob(folder + "/ap*/*SpecData.h5")[0], "r")
    L = h5py.File(glob.glob(f"{DATA}/{visit}/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0], "r")
    t = L["time"][:] - float(epf["time_offset"]); nt = len(t)
    navg = max(1, round(15 * 2.08 / (np.median(np.diff(t)) * 86400)))
    keep = np.ones(nt, bool)
    for a, b in clips:
        keep[a:b] = False
    runs = np.split(np.flatnonzero(keep), np.flatnonzero(np.diff(np.flatnonzero(keep)) > 1) + 1)
    pts = np.concatenate([r[: len(r) // navg * navg].reshape(-1, navg) for r in runs])
    f = h["optspec"][:].astype(float); bad = h["optmask"][:].astype(bool); f[bad] = np.nan
    F = np.nanmean(f[pts], axis=1).T  # [column, point]
    d = SimpleNamespace(F=F, wave=h["wave_1d"][:], x=h["x"][:], t_int=t[pts], ld=L["exotic-ld_quad"][:], lo=L["wave_low"][:],
                        hi=L["wave_hi"][:], t0start=t[np.flatnonzero(keep)[0]], navg=navg, medflux=h["medflux"][:], folder=folder,
                        masked_fraction=float(bad.mean()))
    d.epf, d.clips = epf, clips
    return d


def noise_free_stats(e, k, nref):
    return e[k].var()


def run(visit, runname):
    g_, p = visit.split("_")[1], visit.split("_")[0]
    d = build(visit, runname)
    d.t = d.t_int.mean(1); d.r1 = float(d.epf["r1"]) if "r1" in d.epf else None; d.mid = 0.5 * (d.lo + d.hi)
    u = (d.wave > d.lo[0]) & (d.wave < (3.98 if g_ == "F322W2" else 4.95)) & (np.abs(d.F).sum(1) > 0) & np.isfinite(d.F).all(1)
    ref = float(d.epf["rp"]) ** 2
    n = d.F[u] / d.F[u].mean(1)[:, None]
    d.ld0 = [np.interp(np.median(d.wave[u]), d.mid, d.ld[:, q]) for q in (0, 1)]
    P, f0 = filt(d, ref)
    nt = len(d.t)
    X = np.stack([f0, f0 * (d.t - d.t.mean()), f0 * np.exp(-(d.r1 or 5) * (d.t - d.t0start)), 1 - f0], 1)
    H = np.eye(nt) - X @ np.linalg.pinv(X)
    r = n @ H  # residual of each column [col, t]
    PP = float(P @ P)
    gw = white_gain(HPN)
    res = dict(visit=visit, run=runname, ncol=int(u.sum()), nt=nt, ref_depth=ref, white_gain=gw, folder=str(getattr(d, "folder", "npz")))
    dep = n @ P
    e = hp(dep, HPN)
    # --- method A (size.py): each column's own residual variance
    s2A = (r * r).sum(1) / (nt - 4) * PP
    # --- method B: residuals high-passed across columns (common mode of the row noise removed), same gain bookkeeping
    hr = hp(r.T, HPN).T  # [col, t]
    s2B = hr.var(1) * nt / (nt - 4) * PP / gw  # noise variance of one column's depth if independent; times gw below
    # --- method C: fake transits. A copy of the transit model moved to another time (centre at least half a transit away from the real
    # one and inside the data), fitted together with the real transit, trend and ramp: its depth filter P_k acts on every column's
    # residual. Their scatter over columns, high-passed, against the white prediction sigma^2 P_k.P_k gives the red-noise factor.
    dur = d.t[f0 < 1 - 1e-9]; half = 0.5 * (dur.max() - dur.min()); tmid = 0.5 * (dur.max() + dur.min())
    ts = np.linspace(d.t.min() + 0.6 * half, d.t.max() - 0.6 * half, 61)
    ts = ts[np.abs(ts - tmid) > 1.0 * half]
    Pk, shifts = [], []
    d.t_int_save = d.t_int
    for tc in ts:
        e_ = SimpleNamespace(**vars(d)); e_.epf = dict(d.epf); e_.epf["t0"] = str(float(d.epf["t0"]) + (tc - tmid))
        fk0 = transit(e_, ref); gk = (transit(e_, ref + 1e-5) - fk0) / 1e-5
        Xk = np.stack([1 - fk0] + [X[:, j] for j in range(X.shape[1])], 1)
        Pk.append(np.linalg.pinv(Xk)[0]); shifts.append(tc)
    Pk = np.array(Pk)
    fake = r @ Pk.T  # [col, shift]
    fk = hp(fake, HPN).T  # [shift, col]
    redfac_pred = (Pk * Pk).sum(1)  # [shift]
    kk = np.abs(e) < 6 * np.sqrt(np.median(e**2)) * 1.2
    ge = gw  # exact white gain
    def exc(var_e, noise):
        v = (var_e - noise) / ge
        return v

    out = {}
    ve = e[kk].var()
    nk = int(kk.sum())
    errv = np.sqrt(2 / nk) * ve / ge
    vA = (ve - (s2A[kk] * ge).mean()) / ge
    vB = (ve - (s2B[kk] * ge).mean()) / ge
    cs = fk[:, kk].var(1)  # [shift]: high-passed fake-dip variance over columns
    white_k = (s2A[kk].mean() / PP) * redfac_pred * (nt - 4) / (nt - 4)  # sigma^2 P_k.P_k with sigma^2 from the residuals (A)
    red = float(np.mean(cs / (white_k * ge)))
    noiseC = red * (s2A[kk] * ge).mean()  # white noise of A, times the fake dips' red-noise factor
    vC = (ve - noiseC) / ge
    for tag, v in (("A", vA), ("B", vB), ("C", vC)):
        out[tag] = dict(var_ppm2=v * 1e12, err_ppm2=errv * 1e12, frac=float(np.sign(v) * abs(v) ** 0.5 / ref),
                        frac_lo=float(np.sqrt(max(v - errv, 0)) / ref), frac_hi=float(np.sqrt(max(v + errv, 0)) / ref),
                        ppm=float(np.sign(v) * abs(v) ** 0.5 * 1e6))
    out["C"]["shift_sd_ppm2"] = float(cs.std() / ge * 1e12); out["fake_n_shifts"] = len(ts); out["fake_over_white"] = red; out["fake_over_white_sd"] = float(np.std(cs / (white_k * ge)))
    out["noise_ppm2"] = dict(A=float((s2A[kk] * ge).mean() * 1e12), B=float((s2B[kk] * ge).mean() * 1e12), C=float(noiseC * 1e12), e_var=float(ve * 1e12))
    out["clipped"] = int(len(e) - nk)
    out["commonmode_ratio_B_over_A"] = float(s2B[kk].mean() / s2A[kk].mean())
    # --- neighbour covariance of the hp depths (real) and of the fake dips (noise only), as a fraction of lag 0
    def lagc(v, kmask, lag):
        a, b = v[:-lag], v[lag:]; m = kmask[:-lag] & kmask[lag:]
        return float((a * b)[m].mean())
    lag = {}
    for l in (1, 2, 3):
        real = lagc(e, kk, l); fakes = np.mean([lagc(fk[i], kk, l) for i in range(len(ts))])
        lag[l] = dict(real_over_lag0=real / lagc(e, kk, 1) * lagc(e, kk, 1) / ve if False else real / ve, fake_over_lag0=fakes / cs.mean())
    out["lag_cov"] = lag
    # --- even / odd columns: the same estimates on every second column alone, window 10 (the same span)
    eo = {}
    for par in (0, 1):
        idx = np.arange(par, len(e), 2)
        ee = hp(dep[idx], HPN // 2)
        gw2 = white_gain(HPN // 2)
        k2 = np.abs(ee) < 6 * np.sqrt(np.median(ee**2)) * 1.2
        hr2 = hp(r[idx].T, HPN // 2).T
        sA = ((r[idx] ** 2).sum(1) / (nt - 4) * PP)
        sB = hr2.var(1) * nt / (nt - 4) * PP / gw2
        fk2 = hp(fake[idx], HPN // 2).T
        ve2 = ee[k2].var()
        e2 = np.sqrt(2 / k2.sum()) * ve2 / gw2
        row = {}
        for tag, noise in (("A", (sA[k2] * gw2).mean()), ("B", (sB[k2] * gw2).mean()), ("C", np.mean(fk2[:, k2].var(1) / ((sA[k2].mean() / PP) * redfac_pred * gw2)) * (sA[k2] * gw2).mean())):
            v = (ve2 - noise) / gw2
            row[tag] = dict(ppm=float(np.sign(v) * abs(v) ** 0.5 * 1e6), frac=float(np.sign(v) * abs(v) ** 0.5 / ref),
                            frac_lo=float(np.sqrt(max(v - e2, 0)) / ref), frac_hi=float(np.sqrt(max(v + e2, 0)) / ref))
        eo["even" if par == 0 else "odd"] = row
    out["even_odd_halfwindow"] = eo
    res.update(out)
    np.savez(OUT + f"{visit}_{runname}.npz", e=e, wave=d.wave[u], dep=dep, s2A=s2A, s2B=s2B, kk=kk)
    json.dump(res, open(OUT + f"{visit}_{runname}.json", "w"), indent=1)
    c = {t: res[t] for t in "ABC"}
    print(visit, runname, "cols", res["ncol"], "frac A %.4f B %.4f C %.4f" % tuple(c[t]["frac"] for t in "ABC"),
          "ppm A %.0f B %.0f C %.0f" % tuple(c[t]["ppm"] for t in "ABC"), "cmratio %.2f" % res["commonmode_ratio_B_over_A"], flush=True)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2])
