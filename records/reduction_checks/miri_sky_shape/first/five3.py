"""five.py over all of 5-10 um: star profile, sky level and star flux from our own Stage 3 (electrons per integration); electrons to DN by the gain of the product (sky ratio to the raw ramps, rows 190-325)."""
s=open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/five.py").read()
s=s.replace('for q in X:','''G=np.nanmedian(h["skylev"][:],0); q_=(row>=190)&(row<325); y_=h["y"][:].astype(int); md=h["medflux"][:]; cf=np.nanmedian(G[q_]/(L[row[q_]]*Tv)); print("e- per DN %.2f"%cf)
    M=np.full((416,72),np.nan); L=np.full(416,np.nan); M[np.ix_(row,y_)]=((md if abs(np.nanmedian(md[0]))<.5*np.nanmedian(G) else md-G)+G).T/(cf*Tv); L[row]=G/(cf*Tv)
    for q in X:''').replace("and 180<=x<330","").replace("np.nanmean(M[k]-L[k][:,None],0)","np.nan_to_num(np.nanmean(M[k]-L[k][:,None],0))").replace("five.npz","five3.npz")
exec(s)
