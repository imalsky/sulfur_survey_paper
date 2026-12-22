import sys; f=sys.argv[1]; s=open(f).read()
s=s.replace("line_=''; chi=[0,0]","line_=''; chi=[0,0]; acc=[]").replace("chi[1]+=((dj-d)/ej)**2","chi[1]+=((dj-d)/ej)**2; acc.append((dj,ej,k/b))")
s=s.replace("%(d,*chi))","%(d,*chi)); q=np.array(acc); f0=1e6*a0/b0; w=1/q[:,1]**2; kk=((1-q[:,0]/d)*q[:,2]*w).sum()/(q[:,2]**2*w).sum(); c2=lambda z:(((q[:,0]-z)/q[:,1])**2).sum(); ch=c2(d*(1-kk*q[:,2])); print('    against the plain core depth %.0f: chi2 %.1f; best size k (core fixed, leftover taken at k=1 there) %.2f +- %.2f, chi2 %.1f, error scaled by it'%(f0,c2(f0),kk,(1/d/(q[:,2]**2*w).sum()**.5)*max(1,(ch/6)**.5),ch))")
s=s.replace("a,b,s=fit(y); d=1e6*a/(b-k)","a,b,s=fit(y); a0,b0=a,b; d=1e6*a/(b-k)"); open(f,'w').write(s)
