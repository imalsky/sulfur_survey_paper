import json, numpy as np, pandas as pd, sys
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nircam")
from ldfit import wline
VS = ["WASP-80b_F322W2", "GJ3470b_F322W2", "WASP-107b_F322W2", "WASP-39b_F322W2", "HD209458b_F322W2", "HD189733b_F322W2", "WASP-80b_F444W", "GJ3470b_F444W", "WASP-107b_F444W", "HD209458b_F444W", "HD189733b_F444W"]
rows = []
for V in VS:
    try: r = json.load(open(f"out/rowstep_boot_{V}.json"))
    except FileNotFoundError: print("missing", V); continue
    row = dict(visit=V, mean_ppm=r["mean"], mean_err=r["mean_err"], mean_sig=r["mean"] / r["mean_err"], slope_ppm_per_um=r["slope"], slope_err=r["slope_err"], slope_sig=r["slope"] / r["slope_err"])
    for i in range(4): row[f"q{i+1}_wave_um"] = r["wave_q"][i]; row[f"q{i+1}_ppm"] = r["q"][i]; row[f"q{i+1}_err"] = r["q_err"][i]
    try:
        d = pd.read_csv(f"out/delta_{V}.csv"); s, se, _ = wline(d.wave.values, d.delta.values, d.err.values); row["old_orbit_lsq_slope"] = s; row["old_orbit_lsq_mean"] = np.average(d.delta, weights=1 / d.err ** 2)
    except FileNotFoundError: pass
    row["nboot"] = r["nb"]; row["block_integrations"] = r["block"]; rows.append(row)
df = pd.DataFrame(rows); df.to_csv("out/rowstep_slope.csv", index=False); pd.set_option("display.width", 250); print(df.round(2).to_string())
