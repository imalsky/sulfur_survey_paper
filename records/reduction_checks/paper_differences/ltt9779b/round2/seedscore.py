"""How far a random dither of the raw counts alone moves the NRS2 spectrum: each D<seed> against N and the paper."""
import glob, os
import numpy as np

W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/ltt_trace"


def slope(x, y, err):
    """Weighted straight-line slope, its photon error, both per um."""
    w = 1 / err**2
    xm = (w * x).sum() / w.sum()
    s = (w * (x - xm) ** 2).sum()
    return (w * (x - xm) * y).sum() / s, s**-0.5


KEYS = ("their window 147-1665, glitch out", "their window, glitch kept")
base = np.load(f"{W}/N/final.npz")
wave, pub, epub = base["wave"], base["d_pub"] * 1e6, base["e_pub"] * 1e6
runs = [r for r in sorted(glob.glob(f"{W}/D[0-9]/final.npz"))]
for key in KEYS:
    dn, en = base[key] * 1e6
    err = np.hypot(en, epub)
    b, eb = slope(wave, dn - pub, err)
    print(f"{key}\n  N   minus paper {b:+6.1f} +- {eb:.1f}")
    shift, tilt, spec = [], [], [dn]
    for r in runs:
        d = np.load(r)[key][0] * 1e6
        spec.append(d)
        s = slope(wave, d - dn, err)[0]
        t = slope(wave, d - pub, err)[0]
        shift.append(s); tilt.append(t)
        print(f"  {os.path.basename(os.path.dirname(r)):3s} minus paper {t:+6.1f}; minus N {s:+6.1f}, mean {(d-dn).mean():+5.1f}, rms {(d-dn).std():4.1f}")
    if len(runs) > 1:
        tilt = np.array(tilt); spec = np.array(spec[1:])
        print(f"  dithered: mean tilt {tilt.mean():+.1f}, scatter {tilt.std(ddof=1):.1f}; per-bin scatter {spec.std(0, ddof=1).mean():.1f} ppm; median bin error {np.median(en):.0f}")
        b, eb = slope(wave, spec.mean(0) - pub, err)
        print(f"  average dithered spectrum minus paper {b:+.1f} +- {eb:.1f}")
