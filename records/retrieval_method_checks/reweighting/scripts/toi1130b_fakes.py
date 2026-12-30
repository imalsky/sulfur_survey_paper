"""Do TOI-1130b's pile-ups at the prior edges mean an error? Tests by reweighting the run's saved rows.

    python toi1130b_fakes.py        from the vulcan-retrieval root

Run after spectra.py, exact_spectra.py and toi1130b_so2_rows.py.
Prints: a flat line against the best model; the pile-ups with bands removed or the cloud and offsets restricted; fake
spectra made from known atmospheres (a row's model plus noise of the real errors, that row left out); and SO2 on our
spectrum and on the published one. A pile-up is the weight in an edge region over the prior's weight there.
"""

from pathlib import Path

import numpy as np
import spots
from scipy.special import logsumexp

PUBLISHED = Path.cwd().parent / "sulfur_survey_paper/records/published_spectra/pass_bar_references/TOI-1130b"
INFLATION = 1.38  # the paper's own error inflation (errors_found.md, the TOI-1130b table)
MIN_ESS = 25  # a fake whose reweighted posterior has fewer effective rows is not used
EDGES = {
    "O/H>150": np.log(300 / 150) / np.log(3000),
    "C/O<0.1": (0.1 - 0.025) / (1.2 - 0.025),
    "S/O>10": 0.25,
}  # prior weight
BANDS = {
    "H2O 1.3-1.55": [(1.3, 1.55)], "H2O 1.75-2.05": [(1.75, 2.05)], "H2O 2.5-3.05": [(2.5, 3.05)],
    "CH4 3.15-3.6": [(3.15, 3.6)], "SO2 3.95-4.17": [(3.95, 4.17)], "CO2 4.2-4.55": [(4.2, 4.55)],
    "CO 4.55-5.1": [(4.55, 5.1)], "CO2 and CO 4.2-5.1": [(4.2, 5.1)],
}  # fmt: skip
TRUTHS = ((60, 0.55), (30, 0.55), (10, 0.55), (3, 0.55), (1, 0.55))  # O/H (x solar), C/O; S/O is 1 x solar
N_NOISE, N_ENSEMBLE = 60, 400

run = spots.Run("toi1130b_all_nautilus")
iw = run.iw / run.iw.sum()
exact = np.load(spots.HERE / "exact/out/toi1130b_all_nautilus.npz")  # spectra with the corrected gas overlap
run.mu, run.h = exact["mu"][: len(iw)], (exact["dmu"] - 2.0 * exact["mu"])[: len(iw)]
flat = np.ones(len(run.d))
base = run.fixed(flat)
wl, sigma, data = run.obs["wl"], run.sig.copy(), run.d.copy()


def column(name):
    """Return one sampled parameter of every row."""
    return run.th[:, run.names.index(name)]


oh, co, so = 10 * np.exp(column("lnZ")), 0.5493 * np.exp(column("c_o")), np.exp(column("s_o"))
region = {"O/H>150": oh > 150, "C/O<0.1": co < 0.1, "S/O>10": so > 10}


def weights(log_w):
    """Return normalised weights from their logs."""
    return np.exp(log_w - logsumexp(log_w))


def pile(w):
    """Return each edge region's weight over its prior weight, and the effective number of rows."""
    return {k: w[m].sum() / EDGES[k] for k, m in region.items()} | {"ess": 1 / (w**2).sum()}


def quantile(x, w, q):
    """Return the weighted quantiles of ``x``."""
    o = np.argsort(x)
    return np.interp(q, np.cumsum(w[o]) - 0.5 * w[o], x[o])


def show(label, log_w):
    """Print one line of pile-ups for the given log weights."""
    w = weights(log_w)
    s = pile(w)
    print(
        f"{label:34s} ESS {s['ess']:5.0f}  "
        + "  ".join(f"{k} {s[k]:.2f}" for k in EDGES)
        + f"  median O/H {quantile(oh, w, 0.5):.0f}"
    )


def flat_line():
    """Print the chi-square of a constant depth per detector."""
    chi2 = 0.0
    for g in run.groups:
        q, w = run.g == g, 1 / sigma[run.g == g] ** 2
        chi2 += (w * (data[q] - np.average(data[q], weights=w)) ** 2).sum()
    print(f"flat line per detector: chi-square {chi2:.1f} for {len(data)} bins")


def drivers():
    """Print the pile-ups with bands removed, then with the offsets, cloud or temperature restricted."""
    show("as run", np.log(iw))
    for label, bands in BANDS.items():
        out = np.any([(wl > a) & (wl < b) for a, b in bands], axis=0)
        run.sig = np.where(out, 1e3 * sigma, sigma)
        show(f"without {label} ({out.sum()})", np.log(iw) + run.fixed(flat) - base)
    run.sig = sigma
    off, spots.OFF = spots.OFF, 2e-6
    show("offsets held at 0", np.log(iw) + run.fixed(flat) - base)
    spots.OFF = off
    k, t = column("log10kappa_cloud"), column("Tirr")
    for label, m in {
        "cloud log k < -4": k < -4,
        "cloud log k > -2": k > -2,
        "Tirr 1000-1350 K": (t > 1000) & (t < 1350),
    }.items():
        show(label, np.where(m, np.log(iw), -np.inf))


def fake(j, rng):
    """Return the posterior weights for row ``j``'s spectrum plus noise, with row ``j`` left out."""
    run.d = run.mu[j] + rng.normal(0.0, sigma)
    log_w = np.log(iw) + run.fixed(flat) - base
    run.d = data
    log_w[j] = -np.inf
    return weights(log_w)


def fakes():
    """Print how often fakes pile up as strongly as the data, and how often the 68 % O/H range holds the truth."""
    rng, real = np.random.default_rng(5), pile(iw)
    for z, c in TRUTHS:
        j = np.argmin((np.log10(oh / z) / 0.1) ** 2 + ((co - c) / 0.07) ** 2 + (np.log10(so) / 0.25) ** 2)
        s = [p for p in (pile(fake(j, rng)) for _ in range(N_NOISE)) if p["ess"] >= MIN_ESS]
        rate = "  ".join(f"{k} {np.mean([p[k] >= real[k] for p in s]):.2f}" for k in ("O/H>150", "C/O<0.1"))
        print(
            f"truth O/H {oh[j]:5.1f} C/O {co[j]:.2f} S/O {so[j]:.2f}: {len(s)}/{N_NOISE} usable; as strong as the data: {rate}"
        )
    kept = []
    for j in rng.choice(len(iw), N_ENSEMBLE, p=iw):
        w = fake(j, rng)
        p = pile(w)
        if p["ess"] >= MIN_ESS:
            lo, hi = quantile(oh, w, (0.16, 0.84))
            kept.append((co[j], p["C/O<0.1"] >= real["C/O<0.1"], lo <= oh[j] <= hi))
    c, strong, holds = np.array(kept).T
    print(f"ensemble: {len(kept)}/{N_ENSEMBLE} usable; 16-84 % O/H range holds the truth in {holds.mean():.2f}")
    for a, b in ((0, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 1.0)):
        m = (c >= a) & (c < b)
        print(f"  true C/O {a}-{b}: C/O pile-up as strong as the data in {strong[m].mean():.2f} of {m.sum()}")


def published(scale):
    """Return depth, error, group and the map from our bins to the paper's, over the bins our spectrum covers."""
    d, s, g, to_bins = [], [], [], []
    for file, group in (("SOSS_order1_Barat", "NIRISS"), ("G395H_NRS1", "NRS1"), ("G395H_NRS2", "NRS2")):
        for _, lo, hi, rp, e_lo, e_hi in np.genfromtxt(PUBLISHED / f"{file}.csv", delimiter=",", skip_header=1)[:, 1:]:
            overlap = np.clip(np.minimum(run.obs["wl_hi"], hi) - np.maximum(run.obs["wl_lo"], lo), 0, None) * (
                run.g == group
            )
            if overlap.sum() >= 0.9 * (hi - lo):
                d.append(rp**2)
                s.append(scale * rp * (e_lo + e_hi))
                g.append(group)
                to_bins.append(overlap / overlap.sum())
    return np.array(d), np.array(s), np.array(g), np.array(to_bins)


def so2():
    """Print what a uniform SO2 of 1e-4 gains over none, with the radius, offsets and atmosphere free, and the band alone."""
    z = np.load(spots.HERE / "toi1130b_so2_rows.npz")
    pick, ours = z["idx"], (data, sigma, run.g, np.eye(len(data)))
    for label, (d, s, g, a) in {
        "ours": ours,
        "published, inflated": published(INFLATION),
        "published": published(1.0),
    }.items():
        r = spots.Run("toi1130b_all_nautilus")
        r.h, r.d, r.sig, r.g = run.h[pick] @ a.T, d, s, g
        log_l = {}
        for level in ("0", "0.0001"):
            r.mu = z[level] @ a.T
            log_l[level] = r.fixed(np.ones(len(d)))
        m = (a @ wl > 3.84) & (a @ wl < 4.22)
        sig = []
        for none, some in zip(z["0"] @ a.T, z["0.0001"] @ a.T, strict=True):
            x = np.stack([np.ones(m.sum()), (some - none)[m]], 1) / s[m][:, None]
            cov = np.linalg.inv(x.T @ x)
            sig.append((cov @ x.T @ ((d - none)[m] / s[m]))[1] / np.sqrt(cov[1, 1]))
        gain = 2 * (log_l["0.0001"].max() - log_l["0"].max())
        print(f"SO2 on {label}: best 2 d ln L {gain:.1f}; 3.84-4.22 um alone {np.median(sig):.1f} sigma")


if __name__ == "__main__":
    flat_line()
    drivers()
    fakes()
    so2()
