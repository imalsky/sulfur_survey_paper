"""Prediction of the SO reading in the near infrared: the SO amount that the 8-10 um band needs, put into G395H. Part of the measured depth that SO would supply = H ln(e/(e - X k_SO)), e = exp(depth/H), level tied to the MIRI model with an offset."""
src=open("gas2.py").read().split('print("second absorber')[0]; exec(src); import csv,h5py
A_=np.exp(p1[0])/kS.max()*np.exp(m.max()/Hf-60)
with h5py.File(P+"vulcan-retrieval/data/exomolop/SO.ktable.h5") as h: p,t=h["p"][()],h["t"][()]; q=h["kcoeff"][np.argmin(abs(np.log(p/1e-3))),np.argmin(abs(t-1000))]@h["weights"][()]; l=1e4/h["bin_centers"][()]
print("SO cross section (1 mbar, 1000 K) relative to its 8-9 um mean:",[(a,round(float(q[(l>=a)&(l<a+.1)].mean()/q[(l>=8)&(l<9)].mean()),4)) for a in (2.9,3.0,4.2,4.3,4.4,4.5,4.6,4.7,4.8)])
for f in ("NRS1","NRS2"):
    r=list(csv.reader(l_ for l_ in open(P+f"sulfur_survey_paper/data/inhouse_reductions/WASP-39b/spectrum/G395H_{f}_R100.csv") if l_[:1]!="#")); a=np.array([[float(v) for v in y[1:]] for y in r[1:]]); dd=a[:,3]**2*1e6; ee=2*a[:,3]*a[:,4]*1e6
    ks=np.array([q[(l>=u)&(l<v)].mean() for u,v in a[:,1:3]])
    for off in (0,200,-200): e=np.exp((dd+off)/Hf-60); add=Hf*np.log(e/np.maximum(e-A_*ks,1e-9*e)); j=np.argsort(-add)[:6]; print(f,"MIRI minus NIR offset",off,"part of the measured depth SO would supply:",[(round(float(a[i,0]),2),int(add[i]),"depth",int(dd[i]),"+-",int(ee[i])) for i in sorted(j)])
