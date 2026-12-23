"""Shared code: log-linear least squares of MIRI LRS light curves (transit depth, line, exponential ramp with its rate
profiled and marginalised over 5-100 per day), on row or bin fluxes. Reproduces production Stage 5 (see 01 log)."""
import glob, json, re
import batman, numpy as np, pandas as pd, xarray as xr
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
W = P + "scratch/w107_row_overnight/"
VISITS = ["WASP-107b", "WASP-39b", "WASP-80b", "HAT-P-12b", "HD209458b"]
R1 = np.geomspace(5.0, 100.0, 21)


def epf(path):
    p = {}
    for line in open(path):
        f = line.split("#")[0].split()
        if len(f) > 1:
            try: p[f[0]] = float(f[1])
            except ValueError: p[f[0]] = f[1]
    return p


def load(v):
    top = P + f"data/inhouse_reductions/{v}_MIRI_LRS"
    s3 = glob.glob(top + "/mirimage/Stage3/*/ap*/*SpecData.h5"); assert len(s3) == 1
    d = xr.open_dataset(s3[0]).sortby("x")
    s5 = sorted(glob.glob(top + "/mirimage/Stage5_pub/chunk*/S5_*/ap*"))
    e = epf(s5[0] + "/S5_fit_par.epf")
    ecf = open(glob.glob(s5[0] + "/*.ecf")[0]).read()
    clip = eval(re.search(r"^manual_clip\s+(\[\[.*?\]\])", ecf, re.M).group(1))
    fn = re.search(r"^run_myfuncs\s+\[(.*?)\]", ecf, re.M).group(1)
    s4 = xr.open_dataset(glob.glob(top + "/mirimage/Stage4_pub/*/*/*LCData.h5")[0])
    orb = dict(t0=e["t0"] + e["time_offset"], per=e["per"], a=e["a"], inc=e["inc"], ecc=e["ecc"], w=e["w"])
    t = d.time.values.astype(float)
    keep = np.ones(len(t), bool)
    for a, b in clip: keep[(a or 0):(b if b is not None else len(t))] = False
    prod = {}
    for s in s5:
        for f in glob.glob(s + "/S5_emcee_fitparams_ch*.csv"):
            q = pd.read_csv(f).set_index("Parameter")
            ch = int(re.search(r"_ch(\d+)\.csv", f).group(1)); r = q.loc["rp"]
            prod[ch] = (r["50th"] ** 2 * 1e6, r["50th"] * (r["84th"] - r["16th"]) * 1e6)
    return dict(v=v, d=d, x=d.x.values, wave=d.wave_1d.values.astype(float), t=t, keep=keep, orb=orb, ramp="expramp" in fn,
                ldw=0.5 * (s4.wave_low.values + s4.wave_hi.values), ld=s4["exotic-ld_quad"].values, s4=s4,
                edges=np.loadtxt(top + "/mirimage/bins_pub.txt"), prod=np.array([prod[k] for k in sorted(prod)]),
                opt=d.optspec.values.astype(float), optmask=d.optmask.values, std=d.stdspec.values.astype(float))


def shape(L, wave, t, D0, shift=0.0, orb=None, u=None):
    """-dlog(LC)/dD at depth D0 and log LC(D0), at times t; `shift` moves the mid-transit (days)."""
    o = {**L["orb"], **(orb or {})}
    u = [np.interp(wave, L["ldw"], L["ld"][:, j]) for j in (0, 1)] if u is None else u
    p = batman.TransitParams()
    p.t0, p.per, p.a, p.inc, p.ecc, p.w = o["t0"] + shift, o["per"], o["a"], o["inc"], o["ecc"], o["w"]
    p.limb_dark, p.u = "quadratic", list(u)
    h = 2e-4; out = []
    m = None
    for D in (D0 - h, D0, D0 + h):
        p.rp = np.sqrt(D)
        m = m or batman.TransitModel(p, t)
        out.append(np.log(m.light_curve(p)))
    return (out[0] - out[2]) / (2 * h), out[1]


def sigclip(f, w=21, n=5.0):
    """Good points of a series against a rolling median."""
    r = f - pd.Series(f).rolling(w, center=True, min_periods=5).median().to_numpy()
    return np.abs(r) < n * 1.4826 * np.nanmedian(np.abs(r))


def fit(L, wave, f, good=None, D0=None, r1grid=R1, extra=None, poly=1, keep=None, ramp=None, full=False, u=None, orb=None):
    """Depth and error (ppm) of flux series f. extra: columns added to the linear design (len t)."""
    t = L["t"]; keep = L["keep"] if keep is None else keep
    g = keep & np.isfinite(f) & (f > 0); g = g & (sigclip(f) if good is None else good)
    D0 = D0 or np.median(L["prod"][:, 0]) * 1e-6
    q, l0 = shape(L, wave, t[g], D0, u=u, orb=orb)
    y = np.log(f[g] / np.median(f[g])) - l0; tt = t[g] - t[g].mean(); ts = t[g] - t[keep][0]
    base = [q, np.ones_like(tt)] + [tt ** k for k in range(1, poly + 1)] + ([c[g] for c in extra] if extra else [])
    ramp = L["ramp"] if ramp is None else ramp
    R = []
    for r1 in (r1grid if ramp else [None]):
        A = np.stack(base + ([np.exp(-r1 * ts)] if ramp else []), 1); s = np.sqrt((A ** 2).mean(0)); A = A / s
        N = np.linalg.inv(A.T @ A); b = N @ (A.T @ y); r = y - A @ b
        R.append((r @ r, -b[0] / s[0], N[0, 0] / s[0] ** 2, r, np.linalg.slogdet(N)[1], r1, b / s))
    c2 = np.array([a[0] for a in R]); n = len(y); k = len(R[0][6]) + (1 if ramp else 0); s2 = c2.min() / (n - k)
    if ramp and len(R) > 1:
        lw = -0.5 * (c2 - c2.min()) / s2 + 0.5 * np.array([a[4] for a in R]) + np.log(r1grid)
        w = np.exp(lw - lw.max()); w /= w.sum()
    else: w = np.ones(1)
    dep = np.array([a[1] for a in R]); var = np.array([a[2] for a in R]) * s2
    m = np.sum(w * dep); e = np.sqrt(np.sum(w * (var + dep ** 2)) - m ** 2); ib = int(np.argmin(c2))
    o = ((D0 + m) * 1e6, e * 1e6)
    return (o + (dict(resid=R[ib][3], g=g, rms=np.sqrt(s2) * 1e6, r1=R[ib][5], b=R[ib][6], t=t[g], q=q),)) if full else o


def binflux(F, mask, idx):
    """Sum over rows idx, a masked or missing point filled by its row's median ratio to the sum of the others."""
    f = np.where(mask[:, idx], np.nan, F[:, idx]); med = np.nanmedian(f, 0)
    return np.nanmean(f / med, 1) if len(idx) > 1 else f[:, 0] / med[0]
