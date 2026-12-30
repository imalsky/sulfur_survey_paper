"""Our 6.75-7 um neighbourhood on each paper's own grid, both masks, against the paper."""
import sys, glob, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_settling")
import lib
W = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"; R = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/pass_bar_references/"
F = {"HD209458b": "MIRI_LRS_Chubb", "WASP-107b": "MIRI_LRS_Dyrek", "HAT-P-12b": "MIRI_LRS_Heinke", "WASP-39b": "MIRI_LRS_Eureka", "WASP-80b": "MIRI_LRS_Triantafillides"}
def job(a):
    p, arm, ch = a
    L = lib.load(p); cut = next((c[1] for c in L["clip"] if c[0] == 0), 0)
    d = xr.open_dataset(glob.glob(W + f"{arm}/data/inhouse_reductions/{p}_MIRI_LRS/mirimage/Stage4_pub/*/*/*LCData.h5")[0])
    if ch >= d.sizes["wavelength"]: return None
    L["d"] = d; L["ld"] = d["exotic-ld_quad"].values
    r = lib.fit_one(L, ch, cut, L["ramp"]); return (p, arm, float(d.wavelength.values[ch]), r["depth"] * 1e6, r["err"] * 1e6)
if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex: O = [r for r in ex.map(job, [(p, a, c) for p in F for a in ("prod", "only") for c in range(60)], chunksize=5) if r]
    D = pd.DataFrame(O, columns="p arm wave depth err".split()); D.to_csv(W + "pub.csv", index=False)
    for p in F:
        s = pd.read_csv(R + f"{p}/{F[p]}_pinned.csv"); q = s["rp/rs"]**2 * 1e6; qe = 2e6 * s["rp/rs"] * s["rp/rs_err_low"]
        for arm in ("prod", "only"):
            g = D[(D.p == p) & (D.arm == arm)].set_index("wave"); k = [int(np.argmin(abs(s.wave - w))) for w in g.index]
            z = g.depth.to_numpy() - q.to_numpy()[k]; e = np.hypot(g.err.to_numpy(), 0) ; off = np.median(z); z = z - off
            if arm == "prod": base = g.depth.to_numpy()
            chg = np.flatnonzero(np.abs(g.depth.to_numpy() - base) > 1) if arm == "only" else []
            if arm == "only":
                for c in chg: print(f"{p} {g.index[c]:.3f} um: ours {base[c]-off0:.0f} -> {g.depth.iloc[c]-off:.0f} (+-{e[c]:.0f}); paper {q[k[c]]:.0f} +-{qe[k[c]]:.0f}; paper neighbours {q[k[c]-1]:.0f} {q[k[c]+1]:.0f}; resid {z0[c]:+.0f} -> {z[c]:+.0f}")
                print(f"   rms of all bins ours-paper {np.std(z0):.0f} -> {np.std(z):.0f}")
            else: z0, off0 = z, off
