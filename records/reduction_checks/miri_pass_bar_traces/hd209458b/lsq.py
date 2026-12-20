"""HD 209458b MIRI: least-squares refits of our and Chubb et al.'s light curves, one setting at a time.

Data sets: 'ours' (our Stage 4 `pub` light curves, the 20 compared bins) and 'theirs' (the light curves in the
record's netCDF, Zenodo 20089901, which hold the leaf-2 column of the four-leaf table; first 20 bins, the same
detector rows). Model: batman quadratic transit, fixed orbit and limb darkening, times a systematic model
(c0 + c1 tc)(1 + r0 exp(-r1 ts)) with tc = time - t0 and ts = time - first kept time (the record's form,
sysform.log); 'linear' has r0 = 0. Weighted least squares on the per-point errors (ours) or uniform (theirs);
the depth error is the Jacobian's, scaled by the residual rms (white noise). beta is the time-averaging factor
(Pont et al. 2006) over bins of 10-1000 integrations. Writes lsq_bins.csv (one column per variant) and
lsq_bar.csv (the compare.py bar against each leaf, plus the offset-removed rms in ppm).

usage: python lsq.py
"""

from pathlib import Path

import batman
import numpy as np
import pandas as pd
import xarray as xr
from scipy.optimize import least_squares

from bins_and_leaves import NBIN, RAW, VISIT, bar, ours

HERE = Path(__file__).resolve().parent
LC = VISIT / (
    "mirimage/Stage4_pub/S4_2026-12-18_hd209458b_miri_lrs_mirimage_run1/ap5_bg11/"
    "S4_hd209458b_miri_lrs_mirimage_ap5_bg11_LCData.h5"
)
NC = RAW / "transmission_spectrum_and_light_curves_ExoTiC_vtree2_bin0.25_utc20240111_083853.nc"
PER, INC = 3.52474859, 86.71
OUR_ORB = {"t0": 60139.9825275398543454, "a": 8.81}  # orbit.json (BMJD_TDB)
THEIR_ORB = {"t0": 60139.98408, "a": 8.78}  # Chubb et al. Sec. 3.3 and the netCDF t0 coordinate
CUT = 2000  # integrations cut at the start (ours: 2544 s; theirs: the long baseline)


def load():
    """Both data sets: time (BMJD_TDB), flux, error, kept mask, per-bin quadratic LD and the record's r1."""
    s4 = xr.open_dataset(LC)
    keep = np.logical_not(s4.mask.values)
    keep[:, :CUT] = False
    o = {
        "time": s4.time.values,
        "flux": s4.data.values,
        "err": s4.err.values,
        "keep": keep,
        "ld": s4["exotic-ld_quad"].values,
    }
    nc = xr.open_dataset(NC)
    t = nc.times.values + THEIR_ORB["t0"]
    full = np.full((NBIN, CUT), np.nan)  # pad so index i is integration i, as for ours
    th = {
        "time": np.concatenate([o["time"][:CUT], t]),
        "flux": np.concatenate([full, nc.light_curves.values[:NBIN]], 1),
        "keep": np.concatenate([np.zeros((NBIN, CUT), bool), nc.time_mask.values[:NBIN]], 1),
    }
    th["err"] = np.ones_like(th["flux"])
    th["keep"] &= np.isfinite(th["flux"])
    ld_th = np.stack([nc.limb_darkening_coeff_u1.values[:NBIN], nc.limb_darkening_coeff_u2.values[:NBIN]], 1)
    th["ld"] = ld_th
    rec = {
        "r1": nc.systematic_coeff_r1.values[:NBIN],
        "depth": nc.transit_depth.values[:NBIN],
        "err": nc.transit_depth_error.values[:NBIN],
        "beta": nc.beta.values[:NBIN],
    }
    return o, th, rec


def beta_factor(res: np.ndarray) -> float:
    """Time-averaging beta: mean over bin sizes of the binned rms over the white expectation."""
    sig = res.std()
    out = []
    for n in np.unique(np.logspace(1, 3, 15).astype(int)):
        m = len(res) // n
        b = res[: m * n].reshape(m, n).mean(1)
        out.append(b.std() / (sig / np.sqrt(n) * np.sqrt(m / (m - 1))))
    return float(np.mean(out))


def fit(t, f, e, ld, orb, cut, r1=None, r1_free=False):
    """Fit one light curve; return depth, white-noise depth error, residual rms (ppm), beta and r1 used."""
    t0, a = orb["t0"], orb["a"]
    m = slice(cut, None)
    t, f, e = t[m], f[m], e[m]
    params = batman.TransitParams()
    params.t0, params.per, params.rp, params.a, params.inc = t0, PER, 0.12, a, INC
    params.ecc, params.w, params.limb_dark, params.u = 0.0, 90.0, "quadratic", list(ld)
    bm = batman.TransitModel(params, t)
    tc, ts = t - t0, t - t[0]
    norm = np.median(f)
    f, e = f / norm, e / norm
    use_exp = r1 is not None or r1_free

    def model(p):
        params.rp = p[0]
        sysm = p[1] + p[2] * tc
        if use_exp:
            rr = p[4] if r1_free else r1
            sysm = sysm * (1 + p[3] * np.exp(-rr * ts))
        return bm.light_curve(params) * sysm

    p0 = [0.12, 1.0, 0.0] + ([1e-4] if use_exp else []) + ([20.0] if r1_free else [])
    lo = [0.05, 0.9, -1] + ([-0.05] if use_exp else []) + ([0.5] if r1_free else [])
    hi = [0.2, 1.1, 1] + ([0.05] if use_exp else []) + ([500.0] if r1_free else [])
    r = least_squares(lambda p: (f - model(p)) / e, p0, bounds=(lo, hi), x_scale="jac", xtol=1e-12, ftol=1e-12)
    res = f - model(r.x)
    cov = np.linalg.inv(r.jac.T @ r.jac) * np.sum(r.fun**2) / (len(f) - len(p0))
    rp, srp = r.x[0], np.sqrt(cov[0, 0])
    return {
        "depth": rp**2,
        "err": 2 * rp * srp,
        "rms_ppm": res.std() * 1e6,
        "beta": beta_factor(res),
        "r1": (r.x[4] if r1_free else r1),
    }


def run(data, orb, ld, cut, r1=None, r1_free=False):
    out = []
    for ch in range(NBIN):
        k = data["keep"][ch]
        t, f, e = data["time"][k], data["flux"][ch][k], data["err"][ch][k]
        c = int(np.sum(np.flatnonzero(k) >= 0) - np.sum(np.flatnonzero(k) >= cut))  # kept points before `cut`
        out.append(fit(t, f, e, ld[ch], orb, c, None if r1 is None else r1[ch], r1_free))
    return pd.DataFrame(out)


def main() -> None:
    o, th, rec = load()
    prod = ours()
    their_r1 = rec["r1"]
    V = {
        "O_control": (o, OUR_ORB, o["ld"], CUT, None, False),
        "O_t0": (o, {**OUR_ORB, "t0": THEIR_ORB["t0"]}, o["ld"], CUT, None, False),
        "O_a": (o, {**OUR_ORB, "a": THEIR_ORB["a"]}, o["ld"], CUT, None, False),
        "O_orbit": (o, THEIR_ORB, o["ld"], CUT, None, False),
        "O_ld": (o, OUR_ORB, th["ld"], CUT, None, False),
        "O_exp_r1rec": (o, OUR_ORB, o["ld"], CUT, their_r1, False),
        "O_exp_free": (o, OUR_ORB, o["ld"], CUT, None, True),
        "O_cut10k": (o, OUR_ORB, o["ld"], 10000, None, False),
        "O_theirs_long": (o, THEIR_ORB, th["ld"], CUT, their_r1, False),
        "O_theirs_short": (o, THEIR_ORB, th["ld"], 10000, None, False),
        "O_theirs_lin": (o, THEIR_ORB, th["ld"], CUT, None, False),
        "T_repro_r1rec": (th, THEIR_ORB, th["ld"], CUT, their_r1, False),
        "T_repro_free": (th, THEIR_ORB, th["ld"], CUT, None, True),
        "T_lin": (th, THEIR_ORB, th["ld"], CUT, None, False),
        "T_cut10k": (th, THEIR_ORB, th["ld"], 10000, None, False),
        "T_oursfit": (th, OUR_ORB, o["ld"], CUT, None, False),
    }
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    wave = prod["wave"].to_numpy()
    bins = pd.DataFrame(
        {
            "wave_um": wave,
            "prod_ppm": prod["depth"] * 1e6,
            "prod_err_ppm": prod["err"] * 1e6,
            "rec_beta": rec["beta"],
            "rec_err_ppm": rec["err"] * 1e6,
        }
    )
    rows = []
    for name, args in V.items():
        r = run(*args)
        for col in ("depth", "err"):
            bins[f"{name}_{col}_ppm"] = r[col].to_numpy() * 1e6
        bins[f"{name}_rms_ppm"] = r["rms_ppm"].to_numpy()
        bins[f"{name}_beta"] = r["beta"].to_numpy()
        if name.endswith("free"):
            bins[f"{name}_r1"] = r["r1"].to_numpy()
        d, e = r["depth"].to_numpy(), r["err"].to_numpy()
        # Production errors on the variant's depths for our light curves (the bar's sigma kept as in production)
        e_bar = prod["err"].to_numpy() if name.startswith("O_") else e
        for k in range(4):
            b = bar(d, e_bar, leaves[:, 1 + 2 * k], leaves[:, 2 + 2 * k], wave)
            diff = d - leaves[:, 1 + 2 * k]
            rows.append(
                {
                    "variant": name,
                    "vs": f"leaf{k + 1}",
                    "median": b["median"],
                    "frac2": b["frac2"],
                    "ratio": b["ratio"],
                    "offset_ppm": b["offset_ppm"],
                    "slope_ppm_um": b["slope_ppm_um"],
                    "slope_sig": b["slope_sig"],
                    "rms_ppm": np.std(diff) * 1e6,
                    "max_abs_resid": float(np.max(np.abs(b["resid"]))),
                }
            )
        if name != "O_control":
            b = bar(d, e_bar, bins["O_control_depth_ppm"].to_numpy() / 1e6, prod["err"].to_numpy(), wave)
            rows.append(
                {
                    "variant": name,
                    "vs": "O_control",
                    "median": b["median"],
                    "frac2": b["frac2"],
                    "ratio": b["ratio"],
                    "offset_ppm": b["offset_ppm"],
                    "slope_ppm_um": b["slope_ppm_um"],
                    "slope_sig": b["slope_sig"],
                    "rms_ppm": np.std(d * 1e6 - bins["O_control_depth_ppm"].to_numpy()),
                    "max_abs_resid": np.nan,
                }
            )
        print(name, "done", flush=True)
    bins.to_csv(HERE / "lsq_bins.csv", index=False, float_format="%.5g")
    pd.DataFrame(rows).to_csv(HERE / "lsq_bar.csv", index=False, float_format="%.4g")
    dd = bins["O_control_depth_ppm"] - bins["prod_ppm"]
    print(
        f"harness check, ours: LSQ control minus production median, rms {dd.std():.2f} ppm, mean {dd.mean():.2f}, "
        f"max |{dd.abs().max():.2f}|; LSQ white error / production error median "
        f"{np.median(bins['O_control_err_ppm'] / bins['prod_err_ppm']):.3f}"
    )
    for v in ("T_repro_r1rec", "T_repro_free"):
        dd = bins[f"{v}_depth_ppm"] - rec["depth"] * 1e6
        print(
            f"harness check, theirs ({v}): minus record depths rms {dd.std():.2f} ppm mean {dd.mean():.2f} "
            f"max |{dd.abs().max():.2f}|; record error / LSQ white error median "
            f"{np.median(rec['err'] * 1e6 / bins[f'{v}_err_ppm']):.3f}; record beta median "
            f"{np.median(rec['beta']):.3f}; our beta on their residuals median {bins[f'{v}_beta'].median():.3f}"
        )
    print(
        f"residual rms ours/theirs (linear, their orbit+LD) median "
        f"{np.median(bins['O_theirs_lin_rms_ppm'] / bins['T_lin_rms_ppm']):.3f}; our beta median "
        f"{bins['O_control_beta'].median():.3f}"
    )
    print(pd.DataFrame(rows).to_string(index=False, float_format="%.3f"))


if __name__ == "__main__":
    main()
