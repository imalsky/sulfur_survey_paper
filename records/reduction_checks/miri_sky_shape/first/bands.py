import numpy as np,csv,glob
B="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/"; Z=np.load(B+"five3.npz"); P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
print("depth change if the sky light is taken out (k = 1, optimal weights), ppm; (box of 11)")
for v in Z.files:
    o=Z[v]; r=[l for l in csv.reader(open(glob.glob(P+v+"_MIRI_LRS/spectrum/*R100.csv")[0]))][1:]; rp=np.array([float(x[4]) for x in r]); e=np.array([(float(x[5])+float(x[6]))/2 for x in r])*2*rp*1e6; d=-o[:,6]*o[:,2]*1e6; b=-o[:,5]*o[:,2]*1e6; w=1/e**2; m=(d*w).sum()/w.sum()
    print("%-10s"%v," ".join("%d-%d %+4.0f (%+4.0f)"%(5+k,6+k,d[4*k:4*k+4].mean(),b[4*k:4*k+4].mean()) for k in range(5)),"| our bin error %.0f-%.0f | shift over error per bin: max %.1f | detectability of the shape after one free offset: %.1f sigma, with no offset %.1f"%(e.min(),e.max(),(d/e).max(),np.sqrt((((d-m)/e)**2).sum()),np.sqrt(((d/e)**2).sum())))
s=np.load(B+"shape_b2.npz")["s"]; c=np.arange(72); sel={"ours 11-24,48-60":((c>=11)&(c<25))|((c>=48)&(c<61)),"SPARTA 10-24,47-61":((c>=10)&(c<=24))|((c>=47)&(c<=61)),"CASCADe 12-19,52-59":((c>=12)&(c<=19))|((c>=52)&(c<=59)),"9+ px":((c>=11)&(c<=27))|((c>=45)&(c<=60)),"right only 48-60":(c>=48)&(c<=60),"near 27-29,43-45":((c>=27)&(c<=29))|((c>=43)&(c<=45))}
print("sky excess in columns 31-41 over the background columns, pct of sky (with the flat), rows 222-242-262-290-320-390")
for n,g in sel.items(): print("%-22s"%n," ".join("%+.2f"%(100*(s[a:b][:,31:42].mean()-s[a:b][:,g].mean())) for a,b in ((222,242),(242,262),(262,290),(290,320),(320,390))))
