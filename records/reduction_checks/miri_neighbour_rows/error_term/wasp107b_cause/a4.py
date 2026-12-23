from rows import *
v='WASP-107b'; o=load(v); z=np.load('rows_'+v+'.npz'); m=138; nt=o.n//m   # 15 min
B,s,R=low(o,o.Y,nt); hb=o.h[:m*nt].reshape(nt,m).mean(1); q=o.q0[:m*nt].reshape(nt,m).mean(1); q=q/q.max()
print('15-min residuals ppm (sigma white per bin in row 0). time from mid-transit, in durations')
c=o.h[np.argmax(o.q0)]; print('dur h %.2f'%o.dur,'sig',(s*1e6).round(0))
cy=z['cy'][:m*nt].reshape(nt,m).mean(1); sy=z['sy'][:m*nt].reshape(nt,m).mean(1)
print('   k     q  | bins 0..19 (ppm)')
for i in range(nt): print('%5.2f %4.1f'%((hb[i]-c)/o.dur,q[i]),(B[i]*1e6).round(0).astype(int),'cy %.1f sy %.1f mpx'%((cy[i]-cy.mean())*1e3,(sy[i]-sy.mean())*1e3))
print('bin corr of 15-min residuals, neighbours',np.array([np.corrcoef(B[:,i],B[:,i+1])[0,1] for i in range(19)]))
C=np.corrcoef(B.T); print('mean offdiag',(C.sum()-20)/380)
for nm,x in (('cy',cy),('sy',sy)):
    A=np.stack([q,np.ones(nt),hb,np.exp(-20/24*hb),np.exp(-60/24*hb)],1); xr=x-A@np.linalg.lstsq(A,x,rcond=None)[0]; print(nm,'corr with bins',np.array([np.corrcoef(xr,B[:,i])[0,1] for i in range(20)]))
# which rows make the fake dips at +-0.4 in bins 0,3,6,7
W=z['W'];Y=z['Y'];F=z['F'];X=z['X']
for k in (-.4,.7):
    j=int(np.argmin(abs(o.fin-k))); d,e=run(o,Y,WH,pos=[j]); d,e=d[1],e[1]
    print('k',k); 
    for b in (0,1,2,3,6,7):
        g=(W>=5+.25*b)&(W<5.25+.25*b); print('  bin',b,'rows',X[g],'dip',d[g].round(0),'z',(d/e)[g],'flux',(F[g]/F[g].sum()).round(2))
