"""Which change moved WASP-80b's C/O and S/O between the first fit and the final one.

The first fit's rows are rescored with one change at a time: exact gas mixing, the final NIRCam spectra, the final MIRI
spectrum, the matrix of shared noise. The likelihood is integrated over lnR0 (linear about the row) and the offsets (flat;
their bounds are far away). A row's own ln L is corrected for the scatter of its lnR0 with hfit.log_h. Shifts are in the
first fit's error bars. Run from the vulcan-retrieval root.
"""
import json
import sys
from pathlib import Path

import numpy as np

H = Path(__file__).resolve().parent
sys.path.insert(0, str(H.parent))
import hfit  # noqa: E402
import spots as S  # noqa: E402

NEW = Path("output/survey/wasp80b_all_nautilus")
NAME = "wasp80b_full"
r, x = np.load(S.HERE / "runs" / NAME / "rows.npz"), np.load(H / "out" / f"{NAME}.npz")
old, new = dict(np.load(H / "obs_asrun.npz")), dict(np.load(NEW / "observations.npz"))
for k in ("wl_lo", "wl_hi"):
    if np.abs(old[k] - new[k]).max() > 1e-7:
        raise SystemExit(f"the bins differ in {k}")
g = new["group"].astype(str)
run = S.Run.__new__(S.Run)
run.mu, run.h = x["mu"], x["dmu"] - 2 * x["mu"]
run.th, run.names, run.iw = r["theta"], [str(n) for n in r["names"]], r["iw"] / r["iw"].sum()
run.d, run.sig, run.g, run.groups = old["depth"], old["sigma"], g, list(dict.fromkeys(g))
run.ref = json.loads((S.HERE / "runs" / NAME / "config.nas.json").read_text())["offset_reference"]
lh, scatter = hfit.log_h(run, False)
own = r["log_l"] - lh
print(f"{len(own)} rows, reference {run.ref}, scatter of lnR0 about its fitted centre {scatter:.2f} widths, "
      f"largest |ln R0 step| {np.nanmax(np.abs(hfit.conditional(run)[1])):.4f}")

off = np.stack([(g == k).astype(float) for k in run.groups if k != run.ref], 1)


def log_l(d, cov):
    """Return ln L of each row integrated over lnR0 and the offsets, and its chi-square."""
    chol = np.linalg.cholesky(cov)
    q, _ = np.linalg.qr(np.linalg.solve(chol, off))

    def white(a):
        a = np.linalg.solve(chol, a)
        return a - q @ (q.T @ a)

    res, t = white((d - run.mu).T), white(x["dmu"].T)
    tt, rt, rr = (t * t).sum(0), (res * t).sum(0), (res * res).sum(0)
    chi2 = rr - rt**2 / tt
    return -0.5 * chi2 - 0.5 * np.log(tt), chi2


val = {"C/O": run.th[:, run.names.index("c_o")], "S/O": run.th[:, run.names.index("s_o")], "O/H": run.th[:, run.names.index("lnZ")]}
f = np.load(NEW / "nautilus_posterior.npz")
fn = [str(a) for a in f["param_names"]] if "param_names" in f.files else [str(a) for a in f["names"]]
wf = np.exp(f["log_w"] - f["log_w"].max())
wf /= wf.sum()
fin = {k: f["theta"][:, fn.index(n)] for k, n in (("C/O", "c_o"), ("S/O", "s_o"), ("O/H", "lnZ"))}
m0 = {k: run.iw @ v for k, v in val.items()}
s0 = {k: np.sqrt(run.iw @ (v - m0[k]) ** 2) for k, v in val.items()}


def quant(v, w):
    o = np.argsort(v)
    return np.interp((0.16, 0.5, 0.84), np.cumsum(w[o]) - 0.5 * w[o], v[o])


def show(tag, w, chi2=None):
    w = w / w.sum()
    parts = [f"{k} {(w @ v - m0[k]) / s0[k]:+.2f} [" + " ".join(f"{q:.2f}" for q in quant(v, w)) + "]" for k, v in val.items()]
    print(f"{tag:46s} ESS {1 / (w**2).sum():6.0f}  " + "  ".join(parts) + ("" if chi2 is None else f"  best chi2 {np.nanmin(chi2):.1f}"))


miri, every, none = g == "MIRI", np.ones(len(g), bool), np.zeros(len(g), bool)
nircam = np.logical_not(miri)
one = np.eye(len(g))
ok = np.isfinite(run.mu).all(1) & np.isfinite(own)
show("first fit as run", run.iw)
base = None
for tag, use, corr in (
    ("exact mixing, first data", none, one),
    ("exact mixing, final MIRI", miri, one),
    ("exact mixing, final NIRCam", nircam, one),
    ("exact mixing, final F322W2", g == "F322W2", one),
    ("exact mixing, final F444W", g == "F444W", one),
    ("exact mixing, all final spectra", every, one),
    ("exact mixing, all final spectra, shared noise", every, new["correlation"]),
):
    s = np.where(use, new["sigma"], old["sigma"])
    ll, chi2 = log_l(np.where(use, new["depth"], old["depth"]), np.outer(s, s) * corr)
    lw = np.where(ok, ll - own, -np.inf)
    show(tag, run.iw * np.exp(lw - lw.max()), chi2)
    if base is None:
        base = ll
    else:
        lw = np.where(ok, ll - base, -np.inf)
        show("   that data change alone, first mixing", run.iw * np.exp(lw - lw.max()))
print("final fit" + " " * 60 + "  ".join(f"{k} {(wf @ v - m0[k]) / s0[k]:+.2f} [" + " ".join(f"{q:.2f}" for q in quant(v, wf)) + "]" for k, v in fin.items()))
al = f["theta"][:, fn.index("cloud_alpha")]
w6 = np.where(al < 6, wf, 0)
print(f"final fit, weight at cloud slope above 6: {wf[al > 6].sum():.2f}; below 6 only: " + "  ".join(f"{k} " + " ".join(f"{q:.2f}" for q in quant(v, w6 / w6.sum())) for k, v in fin.items()))
