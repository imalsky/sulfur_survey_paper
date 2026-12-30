"""WASP-107b F444W: our Stage 4 pub light curves refit by least squares with Welbanks et al. 2024's Eureka! record
(Zenodo 10780449, NIRCam_F444W_ECFs: S5 epf orbit t0 59958.247242129, P 5.72148722, a 18.03280, i 89.564, e 0.054,
w -1.92; ld_file LDCoeffs_ATLAS_F444W_nl77.txt as Kipping q; manual_clip [[475,490]]; ypos, ywidth; c0, c1 (file) or
+c2 (Methods text)), 2x2 over orbit and limb darkening, then their whole recipe. As s_followup_f444w_recipe.py of the
F322W2 trace, but with our F444W orbit (orbit.json) and production clip as base. Writes out/w107_f444w*.csv."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import fitgen as G

T = "WASP-107b_F444W"
HERE = Path(__file__).parent
RAW = f"{G.PAPER}/records/published_spectra/raw/zenodo_10780449_WASP-107b_NIRCam_MIRI/unpacked/FinalResults/FinalResults"
OURS = G.our_orbit(T, 5.7214875)
THEIRS = {"t0": 59958.247242129, "per": 5.72148722, "a": 18.03280, "inc": 89.564, "ecc": 0.054, "w": -1.92}
OUR_CLIP, THEIR_CLIP = [(0, 44), (475, 490)], [(475, 490)]
lc = G.load(T)
prod = G.production(T)
bins = pd.read_csv(HERE / f"bins_{T}.csv")
cur = pd.read_csv(HERE / "current_offsets.csv").set_index("target").loc[T]
z = pd.read_csv(f"{G.PAPER}/records/published_spectra/pass_bar_references/WASP-107b/F444W_Welbanks.csv")
keep = np.isin(np.round(z.wave_low, 4), np.round(lc["wave_low"], 4))
q = np.loadtxt(f"{RAW}/NIRCam_F444W_ECFs/LDCoeffs_ATLAS_F444W_nl77.txt")
assert len(q) == len(z), (len(q), len(z))
u_th = np.column_stack(G.q_to_u(q[:, 0], q[:, 1]))[keep]
nch = len(lc["wave_low"])
assert nch == len(prod) == len(bins) == len(u_th)
print(f"{T}: {nch} channels; ours {OURS}; theirs {THEIRS}")
cases = {
    "base": dict(orb=OURS, clip=OUR_CLIP, u=lc["ld_quad"]),
    "orbit_theirs": dict(orb=THEIRS, clip=OUR_CLIP, u=lc["ld_quad"]),
    "ld_theirs": dict(orb=OURS, clip=OUR_CLIP, u=u_th),
    "orbit_ld_theirs": dict(orb=THEIRS, clip=OUR_CLIP, u=u_th),
    "trim_theirs": dict(orb=OURS, clip=THEIR_CLIP, u=lc["ld_quad"]),
    "sys_ypos_ywidth": dict(orb=OURS, clip=OUR_CLIP, u=lc["ld_quad"], ypos=True, ywidth=True),
    "all_linear": dict(orb=THEIRS, clip=THEIR_CLIP, u=u_th, ypos=True, ywidth=True),
    "all_quad": dict(orb=THEIRS, clip=THEIR_CLIP, u=u_th, ypos=True, ywidth=True, quad=True),
    "all_linear_our_ld": dict(orb=THEIRS, clip=THEIR_CLIP, u=lc["ld_quad"], ypos=True, ywidth=True),
    "all_linear_our_orbit": dict(orb=OURS, clip=THEIR_CLIP, u=u_th, ypos=True, ywidth=True),
}
res = {"wave": bins.wave.to_numpy(), "d_prod": prod.d.to_numpy()}
for name, c in cases.items():
    res[name] = np.array([G.Fitter(lc, ch, c["u"][ch], c["orb"], c["clip"], ypos=c.get("ypos", False),
                                   ywidth=c.get("ywidth", False), quad=c.get("quad", False)
                                   ).fit(np.sqrt(prod.d[ch] / 1e6))["rp"] ** 2 * 1e6 for ch in range(nch)])
    print("  done", name, flush=True)
pd.DataFrame(res).to_csv(HERE / "out/w107_f444w_cases.csv", index=False)
base = res["base"]
dpub, eo, ep = bins.d_pub.to_numpy(), bins.e_ours.to_numpy(), bins.e_pub.to_numpy()
rb = base - prod.d.to_numpy()
print(f"rung 1 (LSQ base - production): rms {np.sqrt(np.mean(rb**2)):.2f}, max {np.max(np.abs(rb)):.2f}; offset base "
      f"{G.bar_offset(base, dpub, eo, ep):+.2f} vs production {cur.offset:+.2f} +- {cur.offset_err:.2f}")
t = pd.DataFrame([G.report(k, res[k], base, dpub, eo, ep, cur.offset, cur.offset_err) for k in cases])
t.to_csv(HERE / "out/w107_f444w.csv", index=False)
print(t.round(2).to_string(index=False))
