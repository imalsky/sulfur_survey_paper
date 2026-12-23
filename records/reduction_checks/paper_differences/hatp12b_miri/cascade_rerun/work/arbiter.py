"""Independent slit visit against ours, CASCADe (published; and with the sky left under its trace removed) in the same 0.2 um bins."""
import sys;sys.path.insert(0,'/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/h12_overnight/work')
import numpy as np,score as S
W=S.W+'/work'; x,o,eo,p,ep=np.load(W+'/passbar_published.npy'); s=S.sel
sky=np.array([19,22,23,29,35,40,47,53,53,53,49,57,72,91,111,128,132,133,159,179,190,177,156,178,205.])
f2,e2,_,_=S.load('F2sky'); T={'ours':(o,eo),'CASCADe pub':(p,ep),'CASCADe pub + sky':(p+sky,ep),'real CASCADe F2 + sky':(f2[s],e2[s])}
for half in('4.5','2.5'):
    for m in('200_ramp','300_ramp','300_quad','400_lin','CASCADe SL2c200','CASCADe SL2c400','CASCADe SL1c400'):
        if m.startswith('CAS'):
            if half=='2.5': continue
            d,e,_,_=S.load(m.split()[1]); q=np.column_stack([d,e])[s]
        else: q=np.load(f'{W}/slitspec_{half}_sky_{m}.npy')[s]
        r=[]
        for n,(d,e) in T.items():
            sg=np.hypot(e,q[:,1]); D=d-q[:,0]; 
            c0,_,r0=S.fit(x,D,sg,0); g=x>7; cg,_,rg=S.fit(x[g],D[g],sg[g],0); c1,es,r1=S.fit(x,D,sg,1); k=np.sqrt(max(1,np.sum((r1/sg)**2)/23)); red=x>9
            r.append(f'{n}: slope {c1[0]:5.0f}+-{es[0]*k:3.0f} chi2 {np.sum((r0/sg)**2):4.0f} 9-10 {np.average(D[red],weights=sg[red]**-2):5.0f}')
        print(half,m,'|',' | '.join(r))
