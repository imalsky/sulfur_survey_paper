import sys,numpy as np,score as S
def lev(x,y,e):
    f=lambda a,b:(lambda g:(np.average(y[g],weights=e[g]**-2),g.sum()**-.5*np.median(e[g])))((x>a)&(x<b)&np.isfinite(y))
    g=(x>5.2)&(x<10)&np.isfinite(y); c,sd,r=S.fit(x[g],y[g],e[g],1); return [f(5.2,7),f(7,9),f(9,10)],c[0],sd[0]*max(1,np.sqrt(np.sum((r/e[g])**2)/(g.sum()-2)))
if __name__=='__main__':
    for t in sys.argv[1:]:
        d,e,_,_=S.load(t); l,s,es=lev(S.pw,d,e); print('%-12s 5.2-7 %.0f+-%.0f  7-9 %.0f+-%.0f  9-10 %.0f+-%.0f  slope %.0f+-%.0f'%(t,*l[0],*l[1],*l[2],s,es))
