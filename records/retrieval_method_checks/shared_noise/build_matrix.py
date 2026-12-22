"""Build the HD 189733b error matrices and write them in the retrieval's format, with a check of each.

Recipe: joint block bootstrap of the production refit; its correlation mixed half and half with the bootstrap at one
averaged point (fast noise); the slope variance raised to the fake dips' (lib.SlowSlope). ``quoted`` keeps the
survey's errors and takes the correlation only; ``boot`` takes the matrix's own errors too. The two detectors are two
visits 4.4 days apart, so no term joins them.
"""

import shutil
from pathlib import Path

import numpy as np

import lib
from coverage import SLOW_MIN, templates

MINUTES, KIND, N_BOOT = 5, "fast0.5", 20000
OUT = Path("/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/shared_noise/nas_package/data/survey/hd189b_shared_noise")


def describe(name, C, q, wl, group):
    """Print one matrix's size, shape and stated errors against the quoted ones."""
    r, iu = lib.corr(C), np.triu_indices(len(q), 1)
    e = np.linalg.eigvalsh(r)
    text = [f"  {name:26s} err/quoted {np.median(np.sqrt(np.diag(C)) / q):.2f} | r mean {r[iu].mean():.2f} neighbour {np.diag(r, 1).mean():.2f} max {r[iu].max():.2f} | eig {e[0]:.3f}-{e[-1]:.1f} cond {e[-1] / e[0]:.0f} |"]
    for n, t in templates(group, wl).items():
        A = np.stack([t, np.ones_like(t)], axis=1)
        W = q**-2.0
        H = np.linalg.solve(A.T @ (W[:, None] * A), A.T * W)[0]
        text.append(f"{n} {np.sqrt(H @ C @ H):.1f}/{np.sqrt(H**2 @ q**2):.1f}")
    print(" ".join(text), "(error of the diagonal-weighted amplitude: matrix/quoted)")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    parts = []
    for g in lib.VISITS:
        d = lib.load(g)
        tab, row = lib.survey_table(g, d.lo, d.hi)
        use = np.flatnonzero(row >= 0)
        for k in ("lo", "hi", "wl", "F", "ld", "sd_white"):
            setattr(d, k, getattr(d, k)[use])
        tab = tab.iloc[row[use]].reset_index(drop=True)
        rp = tab["rp/rs"].values
        q = rp * (tab["rp/rs_err_low"] + tab["rp/rs_err_hih"]).values
        lib.linear_fits(d, rp**2)
        truth, res = lib.ramp_truth(d)
        rng = np.random.default_rng(20261222)
        fast = np.cov(lib.bootstrap(d, truth, res, d.sd_white, 0.0, N_BOOT, rng).T)
        slow = lib.SlowSlope(d, truth, q, SLOW_MIN, rng)
        size2 = slow.size2(res, np.cov(res))
        print(f"{g}: {len(q)} bins, slow slope {np.sqrt(size2) * 1e6:.0f} ppm/um in the light curves, {np.sqrt(size2 * slow.response) * 1e6:.0f} on the depths")
        P2 = lib.PPM**2
        describe("fast noise only", fast * P2, q * 1e6, d.wl, g)
        for m in (5, 15, 30):
            raw = np.cov(lib.bootstrap(d, truth, res, d.sd_white, m, N_BOOT, rng).T)
            reg = lib.regularised(raw, fast, KIND)
            wide = slow.widen(reg, fast, q, size2)
            describe(f"{m} min raw", raw * P2, q * 1e6, d.wl, g)
            describe(f"{m} min {KIND}", reg * P2, q * 1e6, d.wl, g)
            describe(f"{m} min {KIND}+slope", wide * P2, q * 1e6, d.wl, g)
            if m == MINUTES:
                final = wide
        describe("final, quoted errors", lib.corr(final) * np.outer(q, q) * P2, q * 1e6, d.wl, g)
        name = f"{g}_NRCALONG_R100.csv"
        shutil.copy(f"{lib.SURVEY}/{name}", OUT / name)
        new = tab.copy()
        new["rp/rs_err_low"] = new["rp/rs_err_hih"] = np.sqrt(np.diag(final)) / (2 * rp)
        new = new.rename(columns={new.columns[0]: ""})
        new.to_csv(OUT / f"{g}_NRCALONG_R100_boot.csv", index=False)
        parts.append((tab["wave"].values, tab["wave_low"].values, tab["wave_hig"].values, np.full(len(q), g), lib.corr(final)))
    wl, lo, hi, group = (np.concatenate([p[k] for p in parts]) for k in range(4))
    n = len(parts[0][0])
    rho = np.zeros((len(wl), len(wl)))
    rho[:n, :n], rho[n:, n:] = parts[0][4], parts[1][4]
    o = np.argsort(wl)
    rho = rho[np.ix_(o, o)]
    rho = 0.5 * (rho + rho.T)
    np.fill_diagonal(rho, 1.0)
    np.savez(OUT / "correlation.npz", correlation=rho, wl_lo=lo[o], wl_hi=hi[o], group=group[o])
    e = np.linalg.eigvalsh(rho)
    print(f"correlation.npz: {rho.shape}, eigenvalues {e[0]:.3f} to {e[-1]:.2f}, condition {e[-1] / e[0]:.0f}")


if __name__ == "__main__":
    main()
