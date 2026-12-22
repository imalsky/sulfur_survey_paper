import sys; sys.path.insert(0,"/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hatp12b")
import time,numpy as np, engine as E, lcs
L=lcs.build("stdspec"); o=E.orbit(); t=L["t"]; p,m=E.transit(t,0.1365,[0.1,0.1],o); f=m.light_curve(p); i=np.flatnonzero(f<1); print("in transit",i.min(),i.max(),len(t),"cadence s",np.median(np.diff(t))*86400,"wave",L["wave"].round(2),L["ncol"],"masked",L["mask"].sum(1))
C=lcs.build("stdspec",cascade=True); U=E.ld_for(L["wave"]); n01=lambda x:(x-x.min())/(x.max()-x.min()); k=np.arange(75,930); s=time.time(); r=E.cpm(t[k],C["flux"][:,k],C["err"][:,k],C["mask"][:,k],U,o,[n01(L["pos"][k]),-n01(t[k]),n01(L["width"][k])]); print(time.time()-s,(r["depth"]*1e6).round(0),np.log10(r["alpha"]).round(1))
