import numpy as np, csv
P="/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
rows=[r for r in csv.reader(open(P+"records/published_spectra/raw/zenodo_10557924/spectra_final.csv"))][2:]
a=np.array([[float(x) for x in r] for r in rows])
r=a[:,3]/a[:,8]; wv=a[:,:2].mean(1); w2=a[:,5:7].mean(1)
b=slice(0,37); m=slice(37,44); d=slice(44,69)
for n,s in (("F322W2",b),("F444W",d)):
    q=r[s]; x=wv[s]; e=a[s,3]
    p=np.polyfit(x-x.mean(),q,1); 
    print(n,"n",len(q),"E/S median %.3f mean %.3f sd %.3f slope %.3f/um; corr with log err %.2f"%(np.median(q),q.mean(),q.std(ddof=1),p[0],np.corrcoef(q,np.log(e))[0,1]))
print("overlap rows (E lo hi depth err | S lo hi depth err)")
for x in a[m]: print(x[[0,1,2,3,5,6,7,8]], round(x[3]/x[8],3))
def smooth(x,y,deg):
    p=np.polyfit(x-x.mean(),np.log(y),deg); z=np.log(y)-np.polyval(p,x-x.mean()); return z.std()*np.sqrt(len(x)/(len(x)-deg-1)),z
for n,s in (("F322W2",b),("F444W",d)):
    for deg in (3,4,5):
        A,za=smooth(wv[s],a[s,3],deg); B,zb=smooth(wv[s],a[s,8],deg); C,_=smooth(wv[s],r[s],1)
        print(n,"deg",deg,"scatter of ln err about smooth: Eureka %.4f SPARTA %.4f corr %.2f"%(A,B,np.corrcoef(za,zb)[0,1]))
dd=(a[:,2]-a[:,7])*1e4
for n,s in (("F322W2",b),("F444W",d)): print(n,"depth E-S mean %.1f sd %.1f ppm; mean err E %.1f S %.1f"%(dd[s].mean(),dd[s].std(ddof=1),a[s,3].mean()*1e4,a[s,8].mean()*1e4))
