"""HD 209458b F322W2 and F444W: our Stage 4 pub light curves refit by least squares with Xue et al. 2024's stated
choices (paper text records/planet_papers/pdf/xue24_hd209.txt Sec. 2 and Table 1): orbit a/R* 8.84, i 86.74 (visit-2
white light, both visits), circular, P 3.52474859, t0 per visit (Eureka!: 59889.72649 F444W visit 1, 59893.25125
F322W2 visit 2); start trim 990 (visit 1, F444W) and 1176 (visit 2, F322W2) integrations; quadratic limb darkening
free in Kipping q1, q2 (uniform 0-1); linear trend c0 + c1 t (as ours). 2x2x2 over orbit, trim and limb darkening.
Usage: hd209.py DET  (F322W2 or F444W). Writes out/hd209_<DET>_cases.csv, out/hd209_<DET>.csv (stdout = log)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import fitgen as G

DET = sys.argv[1]
T = f"HD209458b_{DET}"
HERE = Path(__file__).parent
PER = 3.52474859
OURS = G.our_orbit(T, PER)
XUE = {"t0": {"F444W": 59889.72649, "F322W2": 59893.25125}[DET], "per": PER, "a": 8.84, "inc": 86.74, "ecc": 0.0,
       "w": 90.0}
OUR_CLIP = {"F444W": [(0, 440)], "F322W2": [(0, 587)]}[DET]   # production S5 ecf manual_clip
XUE_CLIP = {"F444W": [(0, 990)], "F322W2": [(0, 1176)]}[DET]
lc = G.load(T)
prod = G.production(T)
bins = pd.read_csv(HERE / f"bins_{T}.csv")
cur = pd.read_csv(HERE / "current_offsets.csv").set_index("target").loc[T]
nch = len(lc["wave_low"])
assert nch == len(prod) == len(bins), (nch, len(prod), len(bins))
assert np.allclose(prod.d, bins.d_ours, atol=1e-6)
print(f"{T}: {nch} channels, {len(lc['t'])} integrations; LC {lc['file']}")
print(f"ours orbit {OURS}; Xue {XUE}; clips ours {OUR_CLIP} Xue {XUE_CLIP}")
cases = {}
for orb in ("ours", "xue"):
    for clip in ("ours", "xue"):
        for ld in ("fixed", "free"):
            cases[f"orbit_{orb}|trim_{clip}|ld_{ld}"] = (OURS if orb == "ours" else XUE,
                                                        OUR_CLIP if clip == "ours" else XUE_CLIP, ld == "free")
res = {"wave": bins.wave.to_numpy(), "d_prod": prod.d.to_numpy()}
for name, (orb, clip, free) in cases.items():
    d, q1, q2 = [], [], []
    for ch in range(nch):
        v = G.Fitter(lc, ch, lc["ld_quad"][ch], orb, clip).fit(np.sqrt(prod.d[ch] / 1e6), fit_q=free)
        d.append(v["rp"] ** 2 * 1e6); q1.append(v.get("q1", np.nan)); q2.append(v.get("q2", np.nan))
    res[name] = np.array(d)
    if free:
        res[name + "|q2_at_bound"] = (np.array(q2) < 1e-4) | (np.array(q2) > 1 - 1e-4)
    print(f"  done {name}", flush=True)
out = pd.DataFrame(res)
out.to_csv(HERE / f"out/hd209_{DET}_cases.csv", index=False)
base = res["orbit_ours|trim_ours|ld_fixed"]
dpub, eo, ep = bins.d_pub.to_numpy(), bins.e_ours.to_numpy(), bins.e_pub.to_numpy()
rb = base - prod.d.to_numpy()
print(f"rung 1 (LSQ base - production): rms {np.sqrt(np.mean(rb**2)):.2f} ppm, max {np.max(np.abs(rb)):.2f}; "
      f"offset base {G.bar_offset(base, dpub, eo, ep):+.2f} vs production {cur.offset:+.2f} +- {cur.offset_err:.2f}")
rows = [G.report(k, res[k], base, dpub, eo, ep, cur.offset, cur.offset_err) for k in cases]
for k in cases:
    if k.endswith("free"):
        print(f"  {k}: q2 at a bound in {int(res[k + '|q2_at_bound'].sum())} of {nch} channels")
t = pd.DataFrame(rows)
t.to_csv(HERE / f"out/hd209_{DET}.csv", index=False)
print(t.round(2).to_string(index=False))
