"""WASP-96b: ours (NRS1, NRS2, SOSS) against every reduction of these data on disk, binned onto common 0.1 um bins."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/paper_differences/all_visits/nirspec")
import lib as L
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
Z = P + "records/published_spectra/raw/zenodo_17065171/WASP-96b_Zenodo/Transmission_Spectra/"
PB = P + "records/published_spectra/pass_bar_references/WASP-96b/"
def zen(name):
    t = pd.read_csv(Z + name, comment="#"); return t.wave.to_numpy(), t.dppm.to_numpy(), t.dppm_err.to_numpy()
def rp_csv(path):
    t = pd.read_csv(path, index_col=0); rp = t["rp/rs"].to_numpy(); e = rp * (t["rp/rs_err_low"] + t["rp/rs_err_hih"]).to_numpy()
    return t.wave.to_numpy(), rp**2 * 1e6, e * 1e6
def tbl(path):
    w, rp, e = [], [], []
    for l in open(path):
        if l.startswith(("\\", "|")) or not l.strip(): continue
        t = l.split(); i = [k for k, x in enumerate(t) if x.startswith("http")]
        if len(i) < 1: continue
        k = i[-1] if len(i) == 1 else i[0]
        w.append(float(t[0])); rp.append(float(t[k + 1])); e.append(abs(float(t[k + 2])))
    w, rp, e = map(np.array, (w, rp, e))
    return w, rp**2 * 1e6, 2 * rp * e * 1e6
S = {}
for det in ("nrs1", "nrs2"):
    v = L.our_visit("WASP-96b", det)
    S[f"ours_{det.upper()}"] = (v["wave"], v["d_emcee"] * 1e6, v["e_ours"] * 1e6)
    S[f"exoTEDRF_{det.upper()}(Zenodo)"] = zen(f"WASP-96b_NIRSpec_G395H_{det.upper()}_transmission_spectrum_PriorLD_Slope_R300.csv")
    S[f"Eureka_fig_{det.upper()}"] = rp_csv(PB + f"G395H_{det.upper()}_R300_eureka_from_figure.csv")
S["ours_SOSS_o1"] = rp_csv(P + "data/inhouse_reductions/WASP-96b_SOSS/spectrum/SOSS_ORDER1_R100.csv")
S["exoTEDRF_SOSS(Zenodo)"] = zen("WASP-96b_NIRISS_SOSS_transmission_spectrum_PriorLD_Slope_R300.csv")
S["SOSS_o1_passbar_ref(Radica)"] = rp_csv(PB + "SOSS_order1_Radica.csv")
for nm, f in (("Radica2023_5310", "WASP_96_b_3.11667_5310_1.tbl"), ("Wang2026_5995", "WASP_96_b_3.11667_5995_1.tbl")):
    try: S[nm] = tbl(P + "records/published_spectra/raw/WASP-96b/" + f)
    except Exception as ex: print(nm, "parse failed", ex)
for k, (w, d, e) in S.items(): print(f"{k:32s} n={len(w):4d} {w.min():.3f}-{w.max():.3f} um  median depth {np.median(d):8.0f} ppm  median err {np.median(e):6.1f}")

def rebin(spec, edges):
    w, d, e = spec; out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (w >= a) & (w < b) & np.isfinite(d) & (e > 0)
        if m.sum() < 2: out.append((np.nan, np.nan)); continue
        ww = 1 / e[m] ** 2; out.append((np.sum(ww * d[m]) / ww.sum(), 1 / np.sqrt(ww.sum())))
    return np.array(out)
def cmp(a, b, lo, hi, step=0.1):
    edges = np.arange(lo, hi + 1e-9, step); A, B = rebin(S[a], edges), rebin(S[b], edges)
    ok = np.isfinite(A[:, 0]) & np.isfinite(B[:, 0]); n = ok.sum()
    if n < 3: return f"{a} - {b}: n={n} too few"
    diff = A[ok, 0] - B[ok, 0]; sg = np.hypot(A[ok, 1], B[ok, 1]); w = 1 / sg**2
    off = np.sum(w * diff) / w.sum(); chi = np.sum(w * (diff - off) ** 2) / (n - 1); err = np.sqrt(chi / w.sum())
    x = 0.5 * (edges[:-1] + edges[1:])[ok]; x = x - x.mean()
    c, cov = np.polyfit(x, diff, 1, w=1 / sg, cov=True)
    return f"{a:30s} - {b:30s}: n={n:3d} offset {off:+7.1f} +- {err:5.1f} ppm  slope {c[0]:+7.1f} +- {np.sqrt(cov[0,0]):5.1f} ppm/um  rms {np.sqrt(np.average((diff-off)**2, weights=w)):.1f}"
print("\n== NRS1, 2.87-5.2 um (0.1 um bins; first bins below 2.87 have errors of 500 ppm and are left out) ==")
for b in ("exoTEDRF_NRS1(Zenodo)", "Eureka_fig_NRS1"):
    print(cmp("ours_NRS1", b, 2.87, 5.17))
print(cmp("exoTEDRF_NRS1(Zenodo)", "Eureka_fig_NRS1", 2.87, 5.17))
print("\n== NRS2, 2.87?-5.2 ==")
for b in ("exoTEDRF_NRS2(Zenodo)", "Eureka_fig_NRS2"):
    print(cmp("ours_NRS2", b, 4.0, 5.3))
print(cmp("exoTEDRF_NRS2(Zenodo)", "Eureka_fig_NRS2", 4.0, 5.3))
print("\n== SOSS order 1, whole range 0.85-2.8, ours against the others ==")
for b in ("exoTEDRF_SOSS(Zenodo)", "SOSS_o1_passbar_ref(Radica)", "Radica2023_5310", "Wang2026_5995"):
    if b in S: print(cmp("ours_SOSS_o1", b, 0.9, 2.8, 0.1))
print(cmp("exoTEDRF_SOSS(Zenodo)", "SOSS_o1_passbar_ref(Radica)", 0.9, 2.8))
print("\n== the junction: mean depth in the last SOSS bins (2.60-2.83) and the first good NRS1 bins (2.87-3.00), ppm ==")
def win(k, a, b):
    w, d, e = S[k]; m = (w >= a) & (w < b); ww = 1 / e[m] ** 2
    return (np.sum(ww * d[m]) / ww.sum(), 1 / np.sqrt(ww.sum()), m.sum()) if m.sum() else (np.nan, np.nan, 0)
for k in S:
    if "SOSS" in k or k.startswith(("Radica", "Wang")): print(f"  {k:32s} SOSS 2.60-2.83: {win(k, 2.60, 2.83)}")
for k in S:
    if "NRS1" in k: print(f"  {k:32s} NRS1 2.87-3.00: {win(k, 2.87, 3.00)}  3.00-3.20: {win(k, 3.00, 3.20)}")
