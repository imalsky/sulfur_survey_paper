"""HD 209458b's MIRI transit depth against the number of detector columns summed, from the raw ramps.

usage: python aperture_width.py WORKERS > aperture_width.log   (Eureka! python)
Linearised counts between neighbouring readings, first and last step dropped, means of 40 integrations. The depth of the
centre alone against the whole trace says whether the star's image changes its width in transit.
"""

import glob, sys
from multiprocessing import Pool

import batman, h5py, numpy as np
from astropy.io import fits

S = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
sys.path.insert(0, S + "records/reduction_checks/miri_settling")
import lib

VISIT, NBIN, NREAD = "HD209458b", 40, 7
LINEARITY = "/scratch/imalsky/crds_cache/references/jwst/miri/jwst_miri_linearity_0032.fits"
HALF_WIDTHS = (0, 1, 2, 3, 5, 7, 10, 15, 20, 25)  # columns either side of the trace centre
BANDS = ((4.6, 5.0), (5.0, 5.5), (5.5, 6.5), (6.5, 8.0), (8.0, 10.0))  # um
with fits.open(LINEARITY) as h:
    COEFFS = h["COEFFS"].data.astype(float)
if COEFFS.shape[1:] != (416, 72):
    COEFFS = COEFFS[:, 528 : 528 + 416, 0:72]


def image(job):
    """Mean image of the counts gained per reading step over NBIN integrations."""
    path, i = job
    with fits.open(path) as h:
        d = np.stack([h["SCI"].section[i : i + NBIN, g] for g in range(NREAD)], 1).astype(float)
    x = np.zeros_like(d)
    for c in COEFFS[::-1]:
        x = x * d + c
    q = np.diff(x, axis=1)
    m = np.median(q, 0)
    sd = 1.4826 * np.median(abs(q - m), 0) + 1e-9
    return np.nanmean(np.where(abs(q - m) < 4 * sd, q, np.nan), 0)[1:-1].mean(0)


if __name__ == "__main__":
    t, jobs = [], []
    for f in sorted(glob.glob(f"{S}data/inhouse_reductions/{VISIT}_MIRI_LRS/uncal/*uncal.fits")):
        with fits.open(f) as h:
            n, p, it = h["SCI"].shape[0], h[0].header, h["INT_TIMES"].data
            m = (it["integration_number"] >= p["INTSTART"]) & (it["integration_number"] <= p["INTEND"])
            tt = it["int_mid_BJD_TDB"][m].astype(float)
        for i in range(0, n - NBIN + 1, NBIN):
            jobs.append((f, i))
            t.append(tt[i : i + NBIN].mean())
    with Pool(int(sys.argv[1])) as pool:
        img = np.stack(pool.map(image, jobs, chunksize=2))
    t = np.array(t)
    L = lib.load(VISIT)
    W = L["white"]
    f3 = sorted(glob.glob(f"{S}data/inhouse_reductions/{VISIT}_MIRI_LRS/mirimage/Stage3/*/ap5_bg11/*SpecData.h5"))[-1]
    wave = np.full(416, np.nan)
    with h5py.File(f3) as h:
        wave[h["x"][:]] = h["wave_1d"][:]
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = W["t0_bmjd"], L["orb"]["per"], W["rp"], W["a_rs"], W["inc"], 0.0, 90.0
    p.limb_dark, p.u = "quadratic", list(L["ldw"])
    shape = (1 - batman.TransitModel(p, t).light_curve(p)) / W["rp"] ** 2
    keep = (t - t[0]) * 24 > 0.5
    for a, b in L["clip"]:
        keep &= np.logical_not((t >= L["t"][max(a, 0)]) & (t < L["t"][min(b, len(L["t"]) - 1)]))
    ramp = W.get("baseline", {}).get("r1", 20.0) or 20.0
    X = np.column_stack([np.ones_like(t), (t - t.mean()) / np.ptp(t), np.exp(-ramp * (t - t[0])), -shape])[keep]
    cov = np.linalg.inv(X.T @ X)

    def depth(y):
        """Depth, its white-noise error (ppm) and the flux of one light curve."""
        b = np.linalg.lstsq(X, y[keep], rcond=None)[0]
        e = y[keep] - X @ b
        return 1e6 * b[3] / b[0], 1e6 * cov[3, 3] ** 0.5 * e.std() / b[0], b[0]

    centre = 20 + int(np.argmax(np.nanmedian(img[:, 200:350, 20:55].mean(1), 0)))
    far = abs(np.arange(72) - centre) >= 28
    far[:6] = far[70:] = False
    for lo, hi in BANDS:
        y = np.nansum(img[:, (wave >= lo) & (wave < hi)], axis=1)
        y -= np.nanmedian(y[:, far], axis=1, keepdims=True)
        full = depth(y[:, centre - 5 : centre + 6].sum(1))
        out = []
        for k in HALF_WIDTHS:
            part = y[:, centre - k : centre + k + 1].sum(1)
            d, _, flux = depth(part)
            ref = y[:, centre - 5 : centre + 6].sum(1)
            err = depth(part / np.median(part) - ref / np.median(ref) + 1)[1]  # error of the difference from 11 columns
            out.append(f"{2 * k + 1}: {d - full[0]:+.0f}+-{err:.0f} ({100 * flux / full[2]:.0f} %)")
        print(
            f"{lo}-{hi} um, depth with 11 columns {full[0]:.0f}+-{full[1]:.0f}; "
            "columns: change of the depth, ppm (share of the light) " + ", ".join(out)
        )
