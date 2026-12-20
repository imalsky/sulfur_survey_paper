"""Where the median error ratio 0.66 (ours / Xue et al. 2024) of the HD 209458b F444W pass bar comes from.

Per published-grid channel: production depth errors and theirs; our per-integration scatter against the photon
noise of our own electrons; least-squares depth errors of our light curves under our fit and under Xue et al.'s
stated choices (first 990 integrations trimmed; quadratic limb darkening free in Kipping's q1, q2; their orbit);
the time-averaging (beta) factor of the residuals. Writes decompose.csv and decompose.log beside this file.

usage: python -E -s decompose.py
"""

import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

HERE = Path(__file__).resolve().parent
BETA_BINS = [8, 15, 30, 60, 120]  # integrations per bin (about 0.5-8 min at 4.09 s)


def beta(resid, nbins=BETA_BINS):
    """Pont et al. 2006 time-averaging factor: rms of binned residuals over the white expectation, max over bins."""
    s1 = np.std(resid)
    out = []
    for n in nbins:
        m = len(resid) // n
        b = resid[: m * n].reshape(m, n).mean(axis=1)
        out.append(np.std(b) / (s1 / np.sqrt(n) * np.sqrt(m / (m - 1))))
    return max(out), out


def columns_per_bin(lc):
    """Median unmasked columns per channel: Eureka! 1.4 Stage 4 stores a channel's flux as the column mean
    (s4_genLC.py: np.ma.mean over the bin), so the photons of one integration are the mean times this count."""
    spec = fl.lcfile().replace("_LCData.h5", "_SpecData.h5")
    with h5py.File(spec, "r") as h:
        w = h["wave_1d"][:]
        good = np.logical_not(h["optmask"][:].astype(bool))
    return np.array(
        [np.median(good[:, (w >= lo) & (w < hi)].sum(axis=1)) for lo, hi in zip(lc["wave_low"], lc["wave_hi"])]
    )


def main():
    lc = fl.load()
    ncol = columns_per_bin(lc)
    prod = fl.production()
    z, d_pub, e_pub = fl.reference()
    rows = []
    for ch in range(len(prod)):
        f = fl.Fitter(lc, ch)
        a = f.fit()
        b = f.fit(fit_q=True)
        g = fl.Fitter(lc, ch, orbit=fl.XUE_ORBIT, clips=fl.XUE_CLIP)
        c = g.fit()
        dd = g.fit(fit_q=True)
        k = fl.keep_mask(fl.OUR_CLIP)
        flux = lc["flux"][ch][k]
        err = lc["err"][ch][k]
        sky = lc["sky"][ch][k]
        photon = np.nanmedian(1 / np.sqrt(flux * ncol[ch]))
        eureka_err = np.nanmedian(err / flux)
        rms = float(np.std(a["resid"]))
        bmax, ball = beta(a["resid"])
        bfree, _ = beta(b["resid"])
        rp = a["rp"]
        to_ppm = 2 * rp * 1e6
        rows.append(
            {
                "ch": ch,
                "wave": 0.5 * (lc["wave_low"][ch] + lc["wave_hi"][ch]),
                "e_prod": prod.loc[ch, "e_ppm"],
                "e_pub": e_pub[ch],
                "ratio_prod": prod.loc[ch, "e_ppm"] / e_pub[ch],
                "sm_prod": prod.loc[ch, "scatter_mult"],
                "photon_ppm": photon * 1e6,
                "eureka_err_ppm": eureka_err * 1e6,
                "rms_ppm": rms * 1e6,
                "ncol": ncol[ch],
                "rms_over_photon": rms / photon,
                "eureka_err_over_photon": eureka_err / photon,
                "rms_over_eureka_err": rms / eureka_err,
                "beta_max_freeLD": bfree,
                "sky_over_flux": float(np.nanmedian(np.abs(sky) / flux)),
                "lsq_fixed_ours": a["rp_err"] * to_ppm,
                "lsq_freeLD_ours": b["rp_err"] * to_ppm,
                "lsq_fixed_xue": c["rp_err"] * to_ppm,
                "lsq_freeLD_xue": dd["rp_err"] * to_ppm,
                "q1": b["q1"],
                "q2": b["q2"],
                "q1_xue": dd["q1"],
                "q2_xue": dd["q2"],
                "n_ours": a["n"],
                "n_xue": c["n"],
                "beta_max": bmax,
                **{f"beta_{n}": v for n, v in zip(BETA_BINS, ball)},
            }
        )
        print(ch, flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(HERE / "decompose.csv", index=False, float_format="%.6g")
    med = t.median(numeric_only=True)
    lines = [
        f"channels {len(t)}; integrations kept: ours {int(med.n_ours)}, Xue {int(med.n_xue)}",
        f"median ratio production/published {np.median(t.ratio_prod):.3f}; blue half (ch<12) "
        f"{np.median(t.ratio_prod[t.ch < 12]):.3f}, red half {np.median(t.ratio_prod[t.ch >= 12]):.3f}; "
        f"min {t.ratio_prod.min():.3f} max {t.ratio_prod.max():.3f}",
        f"per integration (4.09 s): median rms {med.rms_ppm:.0f} ppm, photon {med.photon_ppm:.0f} ppm, Eureka! err "
        f"{med.eureka_err_ppm:.0f} ppm; rms/photon {med.rms_over_photon:.3f}, Eureka! err/photon "
        f"{med.eureka_err_over_photon:.3f}, rms/Eureka! err {med.rms_over_eureka_err:.3f}; production scatter_mult "
        f"{med.sm_prod:.3f}; |sky|/flux {med.sky_over_flux:.2e}; columns per bin {int(med.ncol)}",
        f"LSQ fixed LD, our clip: median err / production err {np.median(t.lsq_fixed_ours / t.e_prod):.3f}",
        "factor steps (median over channels of the ratio of LSQ errors):",
        f"  trim 990 + Xue orbit (fixed LD) / ours: {np.median(t.lsq_fixed_xue / t.lsq_fixed_ours):.3f}",
        f"  free LD / fixed LD (our clip): {np.median(t.lsq_freeLD_ours / t.lsq_fixed_ours):.3f}",
        f"  free LD + trim 990 + Xue orbit / ours: {np.median(t.lsq_freeLD_xue / t.lsq_fixed_ours):.3f}",
        "error ratio against published if our errors had each choice (median of e_prod * step / e_pub):",
        f"  trim only: {np.median(t.e_prod * t.lsq_fixed_xue / t.lsq_fixed_ours / t.e_pub):.3f}",
        f"  free LD only: {np.median(t.e_prod * t.lsq_freeLD_ours / t.lsq_fixed_ours / t.e_pub):.3f}",
        f"  both: {np.median(t.e_prod * t.lsq_freeLD_xue / t.lsq_fixed_ours / t.e_pub):.3f}",
        f"beta (max over {BETA_BINS} integrations): median {med.beta_max:.3f}, range {t.beta_max.min():.3f}-"
        f"{t.beta_max.max():.3f}; with free LD residuals median {med.beta_max_freeLD:.3f}",
        f"free-LD fits: q1 median {med.q1:.3f}, q2 median {med.q2:.3f} (q2 on its 0 bound in "
        f"{int(np.sum(t.q2 < 1e-6))} of {len(t)} channels): the Jacobian error is not the posterior width there",
    ]
    (HERE / "decompose.log").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(
        t[
            [
                "ch",
                "wave",
                "e_prod",
                "e_pub",
                "ratio_prod",
                "sm_prod",
                "rms_over_photon",
                "rms_over_eureka_err",
                "lsq_fixed_ours",
                "lsq_freeLD_ours",
                "lsq_freeLD_xue",
                "q1",
                "q2",
                "beta_max",
                "beta_max_freeLD",
            ]
        ].to_string(float_format="%.3f")
    )


if __name__ == "__main__":
    main()
