import h5py, numpy as np, rfile, sys
S={"H2O":("H2O","1H2-16O","1H2-16O__POKAZATEL.R1e6_0.3-28mu.xsec.petitRADTRANS.h5"),
"CO":("CO","C-O-NatAbund","C-O-NatAbund__HITEMP.R1e6_0.3-28mu.xsec.petitRADTRANS.h5"),
"CO2":("CO2","12C-16O2","12C-16O2__HITEMP.R1e6_0.3-28mu.xsec.petitRADTRANS.h5"),
"CH4":("CH4","12C-1H4","12C-1H4__Hargreaves.R1e6_0.3-28mu.xsec.petitRADTRANS.h5"),
"H2S":("H2S","1H2-32S","1H2-32S__HITRAN.R1e6_0.3-28mu.xsec.petitRADTRANS.h5")}
Twant=[700,1000,1200]; tot=0
for k,a in S.items():
    f=rfile.RF(rfile.url(*a)); h=h5py.File(f); p=h['p'][:]; t=h['t'][:]
    d=h['bin_edges']; n=d.shape[0]; asc=d[0]<d[n-1]
    # locate the 1950-4170 cm-1 slice by bisection (geometric grid)
    def loc(v):
        lo,hi=0,n-1
        while hi-lo>1:
            m=(lo+hi)//2
            if (d[m]<v)==asc: lo=m
            else: hi=m
        return hi
    i,j=sorted((loc(1950.),loc(4170.))); nu=d[i:j]
    ip=[q for q in range(len(p)) if 9e-7<p[q]<1.5]
    it=sorted(set(int(np.argmin(abs(t-w))) for w in Twant)); out=np.empty((len(ip),len(it),j-i),np.float32)
    for u,q in enumerate(ip):
        for v,w in enumerate(it): out[u,v]=np.log10(np.maximum(h['xsecarr'][q,w,i:j],1e-45))
    np.savez(f"opac/{k}.npz",nu=nu,p=p[ip],t=t[it],lx=out); tot+=f.tot
    print(k,p[ip],t[it],nu[[0,-1]],len(nu),"R",nu[0]/abs(nu[1]-nu[0]),"total MB",tot/1e6,"med",np.median(out,axis=2)[:,1],flush=True)
