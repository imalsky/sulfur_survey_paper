"""How large is LTT 9779b's NRS2 tilt among our comparisons with published spectra, one per detector and visit."""
import glob, json, numpy as np
r = []
for f in sorted(glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/*/compare.json")):
    for d, g in json.load(open(f))["groups"].items():
        if isinstance(g, dict) and "slope_over_scaled_err" in g: r.append((f.split("/")[-2], d, g["slope_ppm_per_um"], g["slope_err_scaled_ppm_per_um"], g["slope_err_ppm_per_um"], g["slope_over_scaled_err"]))
z = np.array([x[5] for x in r]); full = np.array([abs(x[2]) / x[4] for x in r]); ns = np.array([x[1] in ("nrs1", "nrs2") for x in r])
for lab, m in (("all", ns | True), ("NIRSpec", ns)): print(f"{lab}: {m.sum()} comparisons, above 3 scaled errors {(z[m] > 3).sum()}, above 3.97 {(z[m] > 3.97).sum()}, median {np.median(z[m]):.2f} (0.67 if only independent noise), scatter factor {np.median(z[m]) / .6745:.2f}")
print("tilt over the full photon error: LTT nrs2", [round(q, 2) for q, x in zip(full, r) if x[0] == "LTT9779b"], "median of all", np.median(full).round(2), "largest", np.sort(full)[-5:].round(2))
for x in sorted(r, key=lambda q: -q[5])[:18]: print(x[0], x[1], "slope %+.0f, scaled error %.0f, photon error %.0f, ratio %.1f" % x[2:])
