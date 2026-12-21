"""F322W2 minus F444W depth in their wavelength overlap, ours and published, per planet (bins of each detector whose
centres fall inside both detectors' compared ranges; error-weighted means). Also the GJ 3470b table with the
authors' -163 ppm put back. Writes stdout (overlap.log)."""
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).parent
for p in ["WASP-80b", "HD189733b", "GJ3470b", "WASP-107b", "HD209458b"]:
    a = pd.read_csv(HERE / f"bins_{p}_F322W2.csv"); b = pd.read_csv(HERE / f"bins_{p}_F444W.csv")
    lo, hi = max(a.wave.min(), b.wave.min()) - 0.01, min(a.wave.max(), b.wave.max()) + 0.01
    A, B = a[(a.wave >= lo) & (a.wave <= hi)], b[(b.wave >= lo) & (b.wave <= hi)]
    def wm(d, e):
        w = 1 / e**2
        return np.sum(w * d) / np.sum(w), 1 / np.sqrt(np.sum(w))
    if len(A) == 0 or len(B) == 0:
        print(f"{p}: no overlap (F322W2 to {a.wave.max():.3f}, F444W from {b.wave.min():.3f})"); continue
    (oa, ea), (ob, eb) = wm(A.d_ours, A.e_ours), wm(B.d_ours, B.e_ours)
    (pa, pea), (pb, peb) = wm(A.d_pub, A.e_pub), wm(B.d_pub, B.e_pub)
    print(f"{p}: overlap {lo+0.01:.3f}-{hi-0.01:.3f} um, {len(A)} F322W2 and {len(B)} F444W bins; "
          f"F322W2-F444W ours {oa-ob:+.0f} +- {np.hypot(ea,eb):.0f}, published {pa-pb:+.0f} +- {np.hypot(pea,peb):.0f}; "
          f"(ours-pub) F322W2 {oa-pa:+.0f}, F444W {ob-pb:+.0f}")
g = pd.read_csv(HERE / "bins_GJ3470b_F322W2.csv")
w = 1 / (g.e_ours**2 + g.e_pub**2)
print(f"GJ3470b F322W2 against the table with +163 ppm restored (their native Pegasus depths): offset "
      f"{np.sum(w*(g.d_ours-(g.d_pub+163)))/np.sum(w):+.1f} ppm")
