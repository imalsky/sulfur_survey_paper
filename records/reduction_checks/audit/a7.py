"""Compare our transmission spectrum with the published Eureka! and Tiberius spectra of the same planet.

Reads `a4_summary.csv` (run from this folder). Prints the weighted offset, the rms in units of the published error
and the slope with wavelength of the difference, for each detector.
"""

import numpy as np, glob, pandas as pd

R = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/reductions/HAT-P-30b/"
P = "/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_data/raw/zenodo_23244472/transmission_spectra/"
S = pd.read_csv("a4_summary.csv")
tot = []
for det in ["nrs1", "nrs2"]:
    g = S[S.det == det].reset_index(drop=True)
    d = R + det
    cols = {}
    for k in ["Eureka", "Tiberius"]:
        mid, wid, dep, err = np.loadtxt(P + f"HAT-P-30b_{k}_R100_{det}.txt", unpack=True)
        cols[k] = (mid, dep, err)
    mid, pub, perr = cols["Eureka"]
    depth = g.rp**2
    derr = 2 * g.rp * g.rps
    # lsq-vs-emcee, scaled errors
    sc = derr * g.ratio
    w = 1 / perr**2
    off = np.sum(w * (depth - pub)) / np.sum(w)
    r = (depth - off - pub) / perr
    print(det, "offset ppm", off * 1e6, "rms", np.sqrt(np.mean(r**2)).round(3), "n>2", (abs(r) > 2).sum())
    # slope of residual vs wavelength
    x = mid - mid.mean()
    y = (depth - pub) * 1e6
    ww = 1 / (perr * 1e6) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * ww[:, None]))
    beta = cov @ (A.T @ (ww * y))
    print(
        "  fit of (ours-pub) ppm: const %.1f +-%.1f, slope %.1f +- %.1f ppm/um"
        % (beta[0], np.sqrt(cov[0, 0]), beta[1], np.sqrt(cov[1, 1]))
    )
    # edges
    print(
        "  ratio ours_err/pub_err: first/last bins",
        (derr / perr).values[[0, 1, -2, -1]].round(2),
        "median",
        np.median(derr / perr).round(3),
    )
    print("  scaled-err ratio median", np.median(sc / perr).round(3))
    print(
        "  last bin: pub depth,err",
        pub[-1],
        perr[-1],
        " ours",
        depth.iloc[-1],
        derr.iloc[-1],
        " resid sigma",
        r.iloc[-1] if hasattr(r, "iloc") else r[-1],
    )
    print("  first bin resid sigma", r[0])
    # chi2 with scaled errors and published errors combined
    comb = np.sqrt(perr**2 + sc**2)
    print("  chi2/N using pub-only err", np.mean(r**2).round(3), "; vs Tiberius-pub diff rms (sigma_pub):", end=" ")
    mt, dt, et = cols["Tiberius"]
    off2 = np.sum(w * (dt - pub)) / np.sum(w)
    print(np.sqrt(np.mean(((dt - off2 - pub) / perr) ** 2)).round(3), " tib offset ppm", off2 * 1e6)
    off3 = np.sum(1 / et**2 * (depth - dt)) / np.sum(1 / et**2)
    print(
        "  ours vs Tiberius offset ppm",
        off3 * 1e6,
        " rms sigma_tib",
        np.sqrt(np.mean(((depth - off3 - dt) / et) ** 2)).round(3),
    )
    tot.append((det, off))
