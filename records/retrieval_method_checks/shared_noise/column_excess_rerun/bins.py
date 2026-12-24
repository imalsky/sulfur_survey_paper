"""Provenance of the *_total_err.csv files and what a different column-scatter fraction would do to each bin's total error."""
import glob, json, os, numpy as np, pandas as pd
D = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
OUT = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/differences/column_error/"
V = ["HD189733b_F322W2", "HD189733b_F444W", "HD209458b_F322W2", "HD209458b_F444W", "WASP-80b_F322W2", "WASP-80b_F444W",
     "WASP-107b_F322W2", "WASP-107b_F444W", "GJ3470b_F322W2", "GJ3470b_F444W", "WASP-39b_F322W2"]
F0 = 0.0039
own = {}
for v in V:
    j = json.load(open(OUT + f"out/{v}_new.json"))["A"]; own[v] = max(j["frac"], 0.0)
POOL4 = 0.00402
rows = []
print("visit | R100 newer than new Stage3 / LC | total newer than R100 | depth identical | base err new/old (median) | depth new-old (ppm, median) | n_implied integer (max dev) | n_implied vs columns of new / old Stage3 grid | % change of total err: pooled 0.00402 med/max ; own med/max ; 0.0044 med/max")
for v in V:
    t = f"{D}{v}/spectrum/"
    mode = v.split("_")[1]
    r = pd.read_csv(t + f"{mode}_NRCALONG_R100.csv", index_col=0); tt = pd.read_csv(t + f"{mode}_NRCALONG_R100_total_err.csv", index_col=0)
    sup = sorted(glob.glob(f"{D}{v}/superseded_*/spectrum/{mode}_NRCALONG_R100.csv"))
    old = pd.read_csv(sup[-1] if v != "HD189733b_F322W2" else sup[0], index_col=0) if sup else None
    s3 = sorted(glob.glob(f"{D}{v}/nrcalong/Stage3/S3_*/ap*/*SpecData.h5"))
    lc = glob.glob(f"{D}{v}/nrcalong/Stage4_sci/*/ap*/*LCData.h5")[0]
    mt = os.path.getmtime
    newer = mt(t + f"{mode}_NRCALONG_R100.csv") > max(mt(s3[-1]), mt(lc))
    tnewer = mt(t + f"{mode}_NRCALONG_R100_total_err.csv") > mt(t + f"{mode}_NRCALONG_R100.csv")
    same_dep = bool(np.array_equal(r["rp/rs"].to_numpy(), tt["rp/rs"].to_numpy()) and np.array_equal(r["wave"].to_numpy(), tt["wave"].to_numpy()))
    base = r[["rp/rs_err_low", "rp/rs_err_hih"]].to_numpy(); tot = tt[["rp/rs_err_low", "rp/rs_err_hih"]].to_numpy()
    rp = r["rp/rs"].to_numpy()[:, None]
    ext = np.sqrt(np.clip(tot**2 - base**2, 0, None))
    nimp = (F0 * rp / 2 / ext) ** 2
    dev = np.abs(nimp - np.round(nimp)).max()
    ratio = (base.mean(1) / old[["rp/rs_err_low", "rp/rs_err_hih"]].to_numpy().mean(1)) if old is not None and len(old) == len(r) else None
    ddep = (r["rp/rs"].to_numpy() ** 2 - old["rp/rs"].to_numpy() ** 2) * 1e6 if ratio is not None else None
    # columns per bin on the Stage 3 wavelength grids (all finite columns; the exact count also drops masked columns)
    import h5py
    cnt = []
    for f in (s3[0], s3[-1]):
        w = h5py.File(f, "r")["wave_1d"][:]
        cnt.append(np.array([((w >= a) & (w < b)).sum() for a, b in zip(r["wave_low"].astype(np.float32), r["wave_hig"].astype(np.float32))]))
    nmed = np.round(nimp.mean(1))
    chg = {}
    for name, f in (("pool", POOL4), ("own", own[v]), ("hi", 0.0044)):
        new = np.hypot(base, ext * f / F0)
        pc = 100 * (new / tot - 1)
        chg[name] = (np.median(pc.mean(1)), pc.mean(1)[np.argmax(np.abs(pc.mean(1)))])
    print(f"{v:17s} {newer} / {tnewer} | {same_dep} | {np.median(ratio):.3f} | {np.median(ddep):+.1f} | {dev:.3f} | implied n median {np.median(nmed):.0f}, new-grid {np.median(cnt[1]):.0f} old-grid {np.median(cnt[0]):.0f}, "
          f"equal on {np.mean(nmed <= cnt[1]):.2f} (<= new count) | pool {chg['pool'][0]:+.2f}/{chg['pool'][1]:+.2f} % ; own({own[v]:.4f}) {chg['own'][0]:+.2f}/{chg['own'][1]:+.2f} % ; 0.0044 {chg['hi'][0]:+.2f}/{chg['hi'][1]:+.2f} %"
          f" | extra/base median {np.median(ext.mean(1)/base.mean(1)):.2f} max {np.max(ext.mean(1)/base.mean(1)):.2f}", flush=True)
    rows.append(dict(visit=v, pooled_med=chg["pool"][0], pooled_max=chg["pool"][1], own_f=own[v], own_med=chg["own"][0], own_max=chg["own"][1], f0044_med=chg["hi"][0], f0044_max=chg["hi"][1],
                     extra_over_base_med=float(np.median(ext.mean(1) / base.mean(1))), nbins=len(r)))
pd.DataFrame(rows).to_csv(OUT + "bin_error_change.csv", index=False, float_format="%.4f")
