"""Uncertainty of the band-mean depth from the correlation matrix of the spectrum's errors (shared_noise.py): new files and, from git,
the old ones. Compare with the grey shift the Stage 3 row step caused (delta_<visit>.csv: new minus old LC at the old orbit)."""
import subprocess, io, json, sys, numpy as np, pandas as pd
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper"
def rd(path, rev=None):
    if rev is None: return pd.read_csv(f"{P}/{path}",index_col=0)
    return pd.read_csv(io.StringIO(subprocess.run(["git","-C",P,"show",f"{rev}:{path}"],capture_output=True,text=True,check=True).stdout),index_col=0)
VIS={"WASP-80b_F322W2":"F322W2","WASP-80b_F444W":"F444W","GJ3470b_F322W2":"F322W2","GJ3470b_F444W":"F444W","WASP-107b_F322W2":"F322W2","WASP-107b_F444W":"F444W","HD209458b_F322W2":"F322W2","HD209458b_F444W":"F444W","WASP-39b_F322W2":"F322W2","HD189733b_F444W":"F444W"}
def smean(df):
    e=2*df["rp/rs"]*0.5*(df["rp/rs_err_low"]+df["rp/rs_err_hih"])*1e6
    R=df[[c for c in df.columns if c.startswith("r") and c[1:].isdigit()]].to_numpy()
    n=len(e); C=R*np.outer(e,e); return float(np.sqrt(np.ones(n)@C@np.ones(n))/n), float(np.sqrt((e**2).sum())/n)
for v,f in VIS.items():
    p=f"data/inhouse_reductions/{v}/spectrum/{f}_NRCALONG_R100_correlation.csv"
    try:
        n=smean(rd(p)); o=smean(rd(p,"d5ed2f0b^"))
    except Exception as ex: print(v,"no correlation file old/new:",str(ex)[:60]); continue
    try: d=pd.read_csv(f"{P}/records/reduction_checks/paper_differences/all_visits/nircam/delta_{v}.csv"); sh=d.delta.mean()
    except Exception: sh=np.nan
    print(f"{v:18s} sigma_mean incl. shared noise: new {n[0]:5.1f}  old {o[0]:5.1f} ppm (independent-bin only: new {n[1]:4.1f} old {o[1]:4.1f});  grey shift from row step (new-old LC, same orbit) {sh:+6.1f}")
