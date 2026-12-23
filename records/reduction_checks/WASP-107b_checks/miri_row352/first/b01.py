import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/w107_row_overnight")
from rl import *
L=load("WASP-107b"); E=L["edges"]; pr=L["prod"]
# floor of the fitter against production (its own Stage 4 light curves)
z=[]
for ch in range(34):
    f=L["s4"].data.values[ch].astype(float); m=np.logical_not(L["s4"].mask.values[ch]); z.append(fit(L,E[ch].mean(),f,good=m)); 
z=np.array(z); print("fitter - production: mean %.1f rms %.1f ppm; error ratio %.3f"%((z-pr)[:,0].mean(),(z-pr)[:,0].std(),np.median(z[:,1]/pr[:,1])))
x=L["x"]; w=L["wave"]
for a,b in E[11:16]: print(f"bin {a:.4f}-{b:.4f} rows",x[(w>=a)&(w<b)])
i={r:int(np.flatnonzero(x==r)[0]) for r in range(300,392)}
# sums of rows weighted by flux
def S(rows,F=L["opt"]): 
    k=[i[r] for r in rows]; f=np.where(L["optmask"][:,k],np.nan,F[:,k]); med=np.nanmedian(f,0); f=np.where(np.isfinite(f),f,med*np.nanmedian(f/med,1)[:,None]); return f.sum(1)
print("production ch13",pr[13],"copy",z[13])
for nm,F in (("optimal",L["opt"]),("box 11 px",L["std"])):
    print(nm)
    for r in range(344,360): print("  row",r,"%.4f  %.0f +- %.0f"%((w[i[r]],)+fit(L,w[i[r]],S([r],F))))
    for rows in ([350,351],[350],[351],[352],[350,351,352],[350,351,352,353],[349,350,351,352],[349,350,351],[353,354,355,356],[352,353,354,355,356]): print("  rows",rows,"%.0f +- %.0f"%fit(L,6.9,S(rows,F)))
