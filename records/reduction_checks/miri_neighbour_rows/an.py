import numpy as np, pandas as pd
W="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_rows/"
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
d=pd.read_csv(W+"ls.csv"); ps=["HD209458b","WASP-107b","HAT-P-12b","WASP-39b","WASP-80b"]
np.set_printoptions(linewidth=220,precision=0,suppress=True)
R={}
for p in ps:
    g=d[d.planet==p]; a={k:g[g.kind==k].sort_values("k") for k in("prod","only","none")}
    s=pd.read_csv(P+f"data/inhouse_reductions/{p}_MIRI_LRS/spectrum/MIRI_LRS_MIRIMAGE_R100.csv")
    sci=s["rp/rs"].to_numpy()**2*1e6; w=s.wave.to_numpy()
    q=a["prod"].depth.to_numpy()
    print(f"\n{p}: LS(prod mask) minus survey product: rms {np.std(q-sci):.0f}, max {np.abs(q-sci-np.median(q-sci)).max():.0f} ppm")
    j=int(np.argmin(abs(w-6.875)))
    for k in a:
        y=a[k].depth.to_numpy(); nb=y[[j-1,j+1]].mean()
        print(f"  {k:5s} bin {w[j]:.3f}: {y[j]:.0f} +- {a[k].err.to_numpy()[j]:.0f}; minus mean of neighbours {y[j]-nb:+.0f}")
    print("  only-prod all bins:",a["only"].depth.to_numpy()-q)
    r=g[g.kind=="row"].set_index("k"); r=r[r.depth.notna()]; R[p]=r
    rr=[]
    for lo,hi in zip(s.wave_low,s.wave_hig):
        x=r[(r.wave>=lo)&(r.wave<hi)]; rr.append((len(x),int((x.index%2==1).sum())))
    print("  rows (all, odd) per bin:",rr)
    y=r.depth; c=y-0.5*(y.shift(1)+y.shift(-1)); ew=1/r.err**2
    odd=r.index%2==1; even=r.index%2==0; ok=np.isfinite(c)
    for l,h in((5,6),(6,7),(7,8),(8,10)):
        m=ok&(r.wave>=l)&(r.wave<h)
        co=np.average(c[m&odd],weights=ew[m&odd]); ce=np.average(c[m&even],weights=ew[m&even])
        print(f"   {l}-{h} um odd minus even row depth {(co-ce)/2:+.0f} ppm (one row's error {r.err[m].median():.0f}, rows {m.sum()})")
    v0=y.loc[343:361].median(); print("   rows 346-358:",[(int(i),round(v-v0)) for i,v in y.loc[346:358].items()], "err",round(r.err.loc[346:358].median()))
D=pd.DataFrame({p:(R[p].depth-R[p].depth.rolling(7,center=True).median()) for p in ps}).loc[260:388]
print("\nrow residual correlations between planets, rows 260-388\n",D.corr().round(2))
for p in ps:
    f=R[p].flux; q=f/(0.5*(f.shift(1)+f.shift(-1)))-1
    print(p,"flux odd vs even alternation",round(float(q[q.index%2==1].loc[300:388].median()),4))
