"""Bar offset of every saved refit case of the NIRCam slope traces, against the current production bins.

Per case: offset = pass-bar weighted mean of (case depth - published), weights 1/(e_ours^2 + e_pub^2) with the
current production and reference errors; delta = weighted mean of (case - trace base) per bin; delta_err = std of
the per-bin change / sqrt(n). remainder = current table offset + delta (what is left if the case's change were
applied to production). base_vs_prod: the trace's LSQ base minus current production depths (rms, weighted mean, max).
Writes harvest.csv and harvest.log (stdout).
"""
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).parent
RC = Path("/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks")
cur = pd.read_csv(HERE / "current_offsets.csv").set_index("target")


def cases_from_case_files(logdir, prefix="case_"):
    out = {}
    for f in sorted(logdir.glob(f"{prefix}*.csv")):
        c = pd.read_csv(f)
        if "d" in c and "wave" in c:
            out[f.stem[len(prefix):]] = (c.wave.to_numpy(), c.d.to_numpy())
    return out


def cases_from_wide(f, skip=("wave",), prefix="", only_d=False):
    c = pd.read_csv(f)
    out = {}
    for col in c.columns:
        if col in skip or col.startswith(("u1", "u2", "err", "e_")):
            continue
        if only_d and not col.startswith("d"):
            continue
        out[prefix + col] = (c.wave.to_numpy(), c[col].to_numpy())
    return out


def align(wave_case, wave_cur):
    idx = np.array([np.argmin(np.abs(wave_case - w)) for w in wave_cur])
    if np.max(np.abs(wave_case[idx] - wave_cur)) > 2e-3:
        raise ValueError("wave mismatch")
    return idx


rows = []


def run(target, trace, cases, base_key):
    b = pd.read_csv(HERE / f"bins_{target}.csv")
    w = 1 / (b.e_ours**2 + b.e_pub**2)
    wv = b.wave.to_numpy()
    tab_off = cur.loc[target, "offset"]
    bw, bd = cases[base_key]
    bd = bd[align(bw, wv)]
    dbp = bd - b.d_ours
    print(f"\n=== {target}  [{trace}]  table offset {tab_off:+.1f} +- {cur.loc[target,'offset_err']:.1f}; "
          f"base '{base_key}' minus current production: rms {np.sqrt(np.mean(dbp**2)):.2f}, "
          f"wmean {np.sum(w*dbp)/np.sum(w):+.2f}, max |{np.max(np.abs(dbp)):.2f}| ppm")
    for k, (cw, cd) in cases.items():
        try:
            cd = cd[align(cw, wv)]
        except ValueError:
            print(f"  {k:45s} skipped (bins differ)"); continue
        off = float(np.sum(w * (cd - b.d_pub)) / np.sum(w))
        ch = cd - bd
        delta = float(np.sum(w * ch) / np.sum(w))
        derr = float(np.std(ch, ddof=1) / np.sqrt(len(ch)))
        med = float(np.median(cd - b.d_pub))
        rows.append(dict(target=target, trace=trace, case=k, case_offset=off, delta=delta, delta_err=derr,
                         remainder=tab_off + delta, median_diff=med))
        print(f"  {k:45s} case off {off:+8.1f}  delta {delta:+8.1f} +- {derr:5.1f}  -> remainder "
              f"{tab_off+delta:+8.1f}  (median diff {med:+.1f})")


T = RC / "WASP-80b_checks/f322w2_slope/logs"
run("WASP-80b_F322W2", str(T.parent), cases_from_case_files(T), "base")
T = RC / "WASP-80b_checks/f444w_slope/logs"
run("WASP-80b_F444W", str(T.parent), cases_from_case_files(T), "base")
T = RC / "GJ3470b_checks/f322w2_slope/logs"
run("GJ3470b_F322W2", str(T.parent), cases_from_case_files(T), "base")
T = RC / "GJ3470b_checks/f444w_slope/logs"
run("GJ3470b_F444W", str(T.parent), cases_from_case_files(T), "base")
T = RC / "WASP-107b_checks/f322w2_slope/logs"
run("WASP-107b_F322W2", str(T.parent), cases_from_case_files(T), "base")
run("WASP-107b_F444W", str(T.parent), cases_from_case_files(T, prefix="f444w_case_"), "base")
# HD 189733b: wide tables; LSQ base is s1 d_lsq
T = RC / "HD189733b_checks/f322w2_slope/logs"
c = {"lsq_base": (pd.read_csv(T / "s1_baseline.csv").wave.to_numpy(), pd.read_csv(T / "s1_baseline.csv").d_lsq.to_numpy()),
     "emcee_at_trace": (pd.read_csv(T / "s1_baseline.csv").wave.to_numpy(), pd.read_csv(T / "s1_baseline.csv").d_emcee.to_numpy())}
names = ["stagger u1 fixed, u2 free (theirs)", "stagger both fixed", "stagger mu_min 0, u1 fixed, u2 free",
         "MPS u1 fixed, u2 free", "MPS both free"]
s2 = pd.read_csv(T / "s2_ld.csv")
for i, n in enumerate(names):
    c["LD: " + n] = (s2.wave.to_numpy(), s2[f"d{i}"].to_numpy())
c.update(cases_from_wide(T / "s3_sys.csv", prefix="sys: "))
c.update(cases_from_wide(T / "s10_pairs.csv", prefix="pairs: "))
run("HD189733b_F322W2", str(T.parent), c, "lsq_base")
c6 = cases_from_wide(T / "s6_x_wave_all.csv", prefix="s6: ")
c6["emcee_at_trace"] = c["emcee_at_trace"]
run("HD189733b_F322W2", str(T.parent) + " (s6 vs its rerun base)", c6, "s6: rerun base (drift on)")
T = RC / "HD189733b_checks/f444w_slope/logs"
s1 = pd.read_csv(T / "s1_baseline.csv")
c = {"lsq_base": (s1.wave.to_numpy(), s1.d_lsq.to_numpy()), "emcee_at_trace": (s1.wave.to_numpy(), s1.d_emcee.to_numpy())}
s2 = pd.read_csv(T / "s2_ld.csv")
for col in s2.columns:
    if col.startswith("d_"):
        c["LD: " + col[2:]] = (s2.wave.to_numpy(), s2[col].to_numpy())
c.update(cases_from_wide(T / "s3_sys_x.csv", prefix="sys: "))
run("HD189733b_F444W", str(T.parent), c, "lsq_base")
pd.DataFrame(rows).to_csv(HERE / "harvest.csv", index=False)
