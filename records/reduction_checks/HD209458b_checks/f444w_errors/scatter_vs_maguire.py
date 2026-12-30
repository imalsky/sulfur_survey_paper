"""Per-integration scatter of our F444W light curves against a second Eureka! reduction of the same visit: the
spectroscopic light curves in Zenodo 22896242 (Maguire & Ahrer 2026 by the record's old page; half-width 3,
background outside +-8). Scatter is the point-to-point rms / sqrt(2) after our trim, scaled to a 0.04 um bin by
sqrt(width / 0.04 um), as photon-limited noise scales. Their bins differ, so channels are compared by matching
centres (nearest). Writes scatter_vs_maguire.log beside this file.

usage: python -E -s scatter_vs_maguire.py
"""

import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fitlib as fl  # noqa: E402

HERE = Path(__file__).resolve().parent
MAG = (
    f"{fl.PAPER}/records/published_spectra/raw/zenodo_22896242_HD209458b_NIRCam/unpacked/Zenodo_upload/"
    "light curves/HD209_f444w_Eureka_spectroscopic_light_curves.h5"
)


def p2p(f, e, k):
    good = k & np.isfinite(f)
    x = f[good] / np.nanmedian(f[good])
    return np.std(np.diff(x)) / np.sqrt(2), np.nanmedian(e[good] / f[good])


def main():
    lc = fl.load()
    k = fl.keep_mask(fl.OUR_CLIP)
    ours = []
    for ch in range(len(lc["wave_low"])):
        s, e = p2p(lc["flux"][ch], lc["err"][ch], k)
        w = lc["wave_hi"][ch] - lc["wave_low"][ch]
        ours.append((0.5 * (lc["wave_low"][ch] + lc["wave_hi"][ch]), s * np.sqrt(w / 0.04), e * np.sqrt(w / 0.04)))
    ours = np.array(ours)
    with h5py.File(MAG, "r") as h:
        data, err, mask = h["data"][:], h["err"][:], h["nan_mask"][:].astype(bool)
        lo, hi, t = h["wave_low"][:], h["wave_hi"][:], h["time"][:]
    data = np.where(mask, data, np.nan)  # the record's nan_mask is True where the data are finite (99.98 %)
    km = np.ones(len(t), bool)
    km[:440] = False
    lines = [
        f"their integrations {len(t)} (ours {fl.NINT}); first time {t[0]:.5f}, ours {lc['t'][0]:.5f}",
        "wave_ours  ours_p2p  ours_err | wave_theirs width_theirs theirs_p2p theirs_err  (ppm per 4.09 s, "
        "scaled to 0.04 um)",
    ]
    ratios = []
    for j in range(len(lo)):
        w = hi[j] - lo[j]
        s, e = p2p(data[j], err[j], km)
        s, e = s * np.sqrt(w / 0.04), e * np.sqrt(w / 0.04)
        mid = 0.5 * (lo[j] + hi[j])
        i = int(np.argmin(np.abs(ours[:, 0] - mid)))
        if abs(ours[i, 0] - mid) > 0.03:
            continue
        ratios.append(ours[i, 1] / s)
        lines.append(
            f"{ours[i, 0]:.3f} {ours[i, 1] * 1e6:8.0f} {ours[i, 2] * 1e6:8.0f} | {mid:.3f} {w:.4f} "
            f"{s * 1e6:8.0f} {e * 1e6:8.0f}"
        )
    lines.append(f"median ours/theirs p2p scatter {np.median(ratios):.3f} over {len(ratios)} matched channels")
    (HERE / "scatter_vs_maguire.log").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
