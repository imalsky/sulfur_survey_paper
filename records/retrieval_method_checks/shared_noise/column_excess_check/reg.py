import numpy as np
from tm import cols
from exc import hp
from cc import prep, ml
win=41; gain=.9452
for v,mods in (("HD189733b",["T800_P0.003","T800_P10","T1100_P0.003","T1100_P10"]),("HD209458b",["T800_P0.003","T800_P10","T1100_P0.003","T1100_P10"])):
  M={m:np.load(f"m_{v}_{m}.npz") for m in mods}
  for f in ("F322W2","F444W"):
    z,y,s,g=prep(f"{v}_{f}",win); dm=np.median(z['dep']); y=y*dm; s=s*dm; a,ea=ml(y,s*gain**.5,g); w=1/(s**2*gain+max(a,0)); w=np.where(g,w,0)
    bw=np.array([ (z['dep']/z['nv'])[i:i+25].sum()/(1/z['nv'])[i:i+25].sum() for i in range(0,len(y)-24,25)])*1e6
    for m in mods:
      base=cols(M[m]['nu'],M[m]['d'],z['w'],1.7)*1e6; bm=np.array([base[i:i+25].mean() for i in range(0,len(y)-24,25)]); k=np.polyfit(bm,bw,1)[0]
      best=None; o=[]
      for fw in (1.2,1.7,2.2):
        for sh in np.arange(-1.5,1.51,.25):
          x=hp(cols(M[m]['nu'],M[m]['d'],z['w'],fw,sh)*1e6,win); b=(w*x*y).sum()/(w*x*x).sum(); e=(w*x*x).sum()**-.5; o.append((b/e,b,e,fw,sh,x))
      z0=[q for q in o if q[3]==1.7 and q[4]==0][0]; best=max(o,key=lambda q:q[0]); x=z0[5]
      null=[]
      for L in list(range(-300,-8))+list(range(9,301)):
        xs=np.roll(x,L); null.append((w*xs*y).sum()/(w*xs*xs).sum()**.5)
      a2,_=ml(y-best[1]*best[5],s*gain**.5,g)
      print(f"{v} {f} {m:12s} lowres slope data/model {k:+.2f}; col model sd {x.std():.0f}: slope at 0 shift {z0[1]:+.2f}+-{z0[2]:.2f} (z {z0[0]:+.1f}), null z sd {np.std(null):.2f} max {np.max(null):.1f}; best z {best[0]:.1f} fwhm {best[3]} shift {best[4]:+.2f} slope {best[1]:.2f}; excess var {a/gain:.0f} -> {a2/gain:.0f} ppm2 (err {ea/gain:.0f})",flush=True)
