"""The 6.92 um bin (index 7): its depth difference at each cut, and our light curve against the record's there.

Prints ours minus column 3 (after the variant's offset) at 6.92 um for the 2000 and 10000 cuts, the per-bin rms
ratio and beta of ours against the record's light curves (10000 cut, their orbit and LD), and the time-binned
residual ours/record ratio of bin 7 against bins 6 and 8. Also the trim that removes exactly 10000 integrations.

usage: python bin692.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

from bins_and_leaves import NBIN, RAW, bar
from lsq import THEIR_ORB, load

HERE = Path(__file__).resolve().parent


def main() -> None:
    b = pd.read_csv(HERE / "lsq_bins.csv")
    leaves = np.loadtxt(RAW / "hd209_ExoTiC_tree_four_leaf_spectra.txt", skiprows=1)[:NBIN]
    wave = b["wave_um"].to_numpy()
    for n in ("O_control", "O_cut10k", "O_theirs_short", "T_cut10k"):
        d, e = b[f"{n}_depth_ppm"].to_numpy() / 1e6, b[f"{n}_err_ppm"].to_numpy() / 1e6
        r = bar(d, e, leaves[:, 5], leaves[:, 6], wave)
        diff = (d - leaves[:, 5]) * 1e6 - r["offset_ppm"]
        print(
            f"{n:15s} 6.92 um: diff {diff[7]:7.1f} ppm, err {e[7] * 1e6:5.1f} (neighbours {e[6] * 1e6:5.1f}, "
            f"{e[8] * 1e6:5.1f}), resid {r['resid'][7]:+.2f}"
        )
    for n in ("O_theirs_short", "T_cut10k"):
        print(
            f"{n} rms ppm bins 6-8: {b[f'{n}_rms_ppm'][6:9].round(0).tolist()}, beta {b[f'{n}_beta'][6:9].round(2).tolist()}"
        )
    print(
        "rms ratio ours/theirs bins 5-9:", (b["O_theirs_short_rms_ppm"] / b["T_cut10k_rms_ppm"])[5:10].round(3).tolist()
    )
    o, th, _ = load()
    t = o["time"]
    print(
        "trim for 10000 integrations: t[9999], t[10000] after the first (s):",
        round((t[9999] - t[0]) * 86400, 2),
        round((t[10000] - t[0]) * 86400, 2),
    )
    # Normalised light curves on the common kept span (integrations 10000 on), binned by 500 integrations
    sl = slice(10000, None)
    edges = np.arange(10000, len(t) + 1, 500)
    print("\nours/record flux ratio, binned 500 ints, minus its median (ppm); bins 6, 7, 8")
    rows = []
    for ch in (6, 7, 8):
        fo, ft = o["flux"][ch][sl] / np.nanmedian(o["flux"][ch][sl]), th["flux"][ch][sl]
        ft = ft / np.nanmedian(ft)
        ok = np.isfinite(ft) & o["keep"][ch][sl] & th["keep"][ch][sl]
        q = np.where(ok, fo / ft, np.nan)
        rows.append([np.nanmean(q[a - 10000 : c - 10000]) for a, c in zip(edges[:-1], edges[1:])])
    rows = np.array(rows)
    rows -= np.nanmedian(rows, 1, keepdims=True)
    tmid = [(t[a] - THEIR_ORB["t0"]) * 24 for a in edges[:-1]]
    for i, tm in enumerate(tmid):
        print(f"{tm:6.2f} h  " + " ".join(f"{x * 1e6:7.0f}" for x in rows[:, i]))


if __name__ == "__main__":
    main()
