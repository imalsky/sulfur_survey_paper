"""Follow-up numbers: (1) which limb darkening our F322W2 light curves prefer (from logs/case_*.csv); (2) whether a
quadratic time term earns its place, as delta BIC on the white light curve and summed over channels, our limb
darkening, our orbit, production clip; (3) F444W (1185/9): base, sys_quad and ld_theirs refits of our Stage 4 pub
light curves against Welbanks et al.'s F444W table, and the c2 delta BIC there. Writes logs/s_followup.log (stdout)
and logs/f444w_case_<name>.csv.

BIC = chi2 / s + k ln n, with s the linear fit's chi2 per degree of freedom (the scatter multiplier's role), so
delta BIC (quadratic - linear) = delta chi2 / s + ln n; negative favours c2.
"""

from pathlib import Path
import glob
import sys

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as F  # noqa: E402

OUT = Path(__file__).resolve().parent / "logs"
PAPER = F.PAPER


def dbic(lin, quad):
    s = lin["chi2"] / (lin["n"] - 3)
    return (quad["chi2"] - lin["chi2"]) / s + np.log(lin["n"])


def white(top, clips, orbit, nint):
    F.NINT = nint
    f = glob.glob(f"{top}/nrcalong/Stage4_pub/S4_*/ap*/*_LCData.h5")[0]
    d = xr.open_dataset(f)
    fl, er, m = d.flux_white.values.copy(), d.err_white.values.copy(), d.mask_white.values.copy()
    fl[m] = np.nan
    er[m] = np.nan
    u = d["exotic-ld_quad_white"].values.reshape(-1, 2)[0]
    lc = {
        "t": d.time.values.copy(),
        "flux": fl[None, :],
        "err": er[None, :],
        "y": d.centroid_y.values,
        "sy": d.centroid_sy.values,
    }
    d.close()
    lin = F.Fitter(lc, 0, u, orbit=orbit, clips=clips).fit()
    quad = F.Fitter(lc, 0, u, orbit=orbit, clips=clips, quad=True).fit()
    print(
        f"  white light (u {u.round(4)}): n {lin['n']}, chi2/dof linear {lin['chi2'] / (lin['n'] - 3):.2f}; "
        f"c2 {quad['c2']:+.5f} +- {quad['c2_err']:.5f} /day^2 ({quad['c2'] / quad['c2_err']:+.1f} sigma, error "
        f"scaled to chi2/dof 1); delta BIC {dbic(lin, quad):+.1f}"
    )


print("== 1. F322W2: our MPS-ATLAS limb darkening against their ExoCTK ATLAS (both fixed; our orbit, clip, linear)")
b, t = (pd.read_csv(OUT / f"case_{n}.csv") for n in ("base", "ld_theirs"))
sc = b.chi2 / (b.n - 3)
dchi = (t.chi2 - b.chi2) / sc
print(
    f"  summed scaled chi2(theirs) - chi2(ours) over 100 channels {dchi.sum():+.1f} (positive favours ours); "
    f"prefer ours {(dchi > 0).sum()}, theirs {(dchi < 0).sum()}; raw unscaled sum {(t.chi2 - b.chi2).sum():+.1f}"
)

print("\n== 2. F322W2: does c2 earn its place (our LD, our orbit)")
white(F.TOP, F.OUR_CLIP, F.OURS_ORBIT, 1293)
for lab, ln, qn in (("production trim", "base", "sys_quad"), ("no trim", "trim_none", "sys_quad_no_trim")):
    lin, quad = pd.read_csv(OUT / f"case_{ln}.csv"), pd.read_csv(OUT / f"case_{qn}.csv")
    db = np.array([dbic(lin.iloc[i], quad.iloc[i]) for i in range(len(lin))])
    print(
        f"  channels, {lab}: summed delta BIC {db.sum():+.1f}; channels with delta BIC < 0: {(db < 0).sum()} of "
        f"{len(db)}, < -10: {(db < -10).sum()}"
    )

print("\n== 3. F444W (1185/9)")
TOP4 = f"{PAPER}/data/inhouse_reductions/WASP-107b_F444W"
ORB4 = {
    "t0": 60129.891916703375,
    "per": 5.7214875,
    "a": 18.103578251179705,
    "inc": 89.69783511094147,
    "ecc": 0.0,
    "w": 90.0,
}  # orbit.json, circular; period targets.toml
CLIP4 = [(0, 44), (475, 490)]  # production S5 ecf manual_clip
REC4 = f"{F.RAW}/NIRCam_F444W_ECFs"
epf = open(f"{REC4}/S5_WASP107b_transit_F444W_fitpar.epf").read().split("\n")
cl = [ln.split()[0] for ln in epf if ln.strip() and not ln.lstrip().startswith("#") and ln.split()[0][:1] == "c"]
print(f"  their F444W epf polynomial lines: {cl}")
F.NINT = 625
F.TOP = TOP4
lc = F.load(glob.glob(f"{TOP4}/nrcalong/Stage4_pub/S4_*/ap*/*_LCData.h5")[0])
nch = len(lc["wave_low"])
prod = F.production()
z = pd.read_csv(f"{PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F444W_Welbanks.csv")
keep = np.isin(np.round(z.wave_low, 4), np.round(lc["wave_low"], 4))
z = z[keep].reset_index(drop=True)
assert len(z) == nch and np.allclose(z.wave_low, lc["wave_low"], atol=1e-5)
rp = z["rp/rs"].to_numpy()
d_pub = rp**2 * 1e6
e_pub = 2 * rp * 0.5 * (z["rp/rs_err_low"] + z["rp/rs_err_hih"]).to_numpy() * 1e6
u_th = F.q_to_u(np.loadtxt(f"{REC4}/LDCoeffs_ATLAS_F444W_nl77.txt"))[keep]
wave, e_prod = prod.wave.to_numpy(), prod.e.to_numpy()
s = F.bar_slope(wave, prod.d.to_numpy(), e_prod, d_pub, e_pub)
print(
    f"  production: {nch} bins, slope {s['slope']:+.1f} +- {s['slope_err_scaled']:.1f} = {s['n_sigma']:.2f}, median "
    f"{s['med_abs']:.3f}, error ratio {np.median(e_prod / e_pub):.2f}"
)
white(TOP4, CLIP4, ORB4, 625)
res = {}
for name, kw in (("base", {}), ("sys_quad", {"quad": True}), ("ld_theirs", {"u": u_th})):
    rows = []
    for ch in range(nch):
        u = kw.get("u", lc["ld_quad"])[ch]
        v = F.Fitter(lc, ch, u, orbit=ORB4, clips=CLIP4, quad=kw.get("quad", False)).fit()
        rows.append(
            {"ch": ch, "rp": v["rp"], "rp_err": v["rp_err"], "c2": v.get("c2", np.nan), "chi2": v["chi2"], "n": v["n"]}
        )
    df = pd.DataFrame(rows)
    df["wave"], df["d"], df["e"] = wave, df.rp**2 * 1e6, 2 * df.rp * df.rp_err * 1e6
    df.to_csv(OUT / f"f444w_case_{name}.csv", index=False)
    res[name] = df
    a = F.bar_slope(wave, df.d.to_numpy(), e_prod, d_pub, e_pub)
    o = F.bar_slope(wave, df.d.to_numpy(), df.e.to_numpy(), d_pub, e_pub)
    print(
        f"  {name:9s} production errors: slope {a['slope']:+6.1f} +- {a['slope_err_scaled']:4.1f} = {a['n_sigma']:.2f}, "
        f"median {a['med_abs']:.3f}, frac>2 {a['frac2']:.2f}, err ratio {np.median(e_prod / e_pub):.2f} | own "
        f"errors: {o['slope']:+6.1f} = {o['n_sigma']:.2f}, median {o['med_abs']:.3f}, err ratio "
        f"{np.median(df.e / e_pub):.2f}"
    )
db = np.array([dbic(res["base"].iloc[i], res["sys_quad"].iloc[i]) for i in range(nch)])
print(
    f"  channels: summed c2 delta BIC {db.sum():+.1f}; delta BIC < 0 in {(db < 0).sum()} of {nch}; c2 mean "
    f"{res['sys_quad'].c2.mean():+.4f} +- {res['sys_quad'].c2.std(ddof=1) / np.sqrt(nch):.4f} /day^2"
)
