"""What makes the ERS ATOCA - ERS box order 2 difference? (a) order 1 light removed by ATOCA: put its flux deficit in with the order 1 light curve of the same column; (b) isolated samples; (c) which columns and times."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0])
w=D["box"][0]; idx=X.blocks(nt,20,1000,np.random.default_rng(3)); oot=np.r_[0:180,410:nt]; c=np.flatnonzero((w>=lo[0])&(w<hi[-1]))
with h5py.File(f"{S3.S}/supreme-SPOON_box_stellar_spectra.h5") as h: O1=h["flux_order_1"][()].astype(float)
B,A=D["box"][1],D["atoca"][1]; fb,fa=np.nanmedian(B[oot],0),np.nanmedian(A[oot],0); L1=O1/np.nanmedian(O1[oot],0); L1=np.array([np.nanmedian(L1[:,max(0,k-10):k+11],1) for k in range(2048)]).T
D["mix"]=(w,B-(fb-fa)*L1); D["static"]=(w,B-(fb-fa))
def s(a,b,kind="lin"): q=score(a,b,kind,"R100",idx); return "%+5.0f +- %3.0f (%+5.1f +- %.1f)"%(q[0],q[1].std(),q[2],q[3].std())
print("removed light, % of order 2:",[(round(a,2),round(float(100*np.nanmedian((1-fa/fb)[(w>=a)&(w<a+.03)])),2)) for a in np.arange(.63,.86,.03)])
for k in ("lin","quad"): print(k,"box less order-1 light - box",s("mix","box",k),"| atoca - (box less order-1 light)",s("atoca","mix",k),"| if that light were static instead: static - box",s("static","box",k))
for n,P in (("atoca-box",A-B-(fa-fb)*L1),("ours-box",D["ours"][1]*np.nanmedian(fb[c]/np.nanmedian(D["ours"][1][oot],0)[c])-B)):
    P=P-np.nanmedian(P,0); sg=1.4826*np.nanmedian(abs(P),0); z=P/sg; pn=1.4826*np.nanmedian(abs(np.diff(B,axis=0)),0)/2**.5
    print(n,"typical difference / noise of the box light curve: %.2f"%np.nanmedian((sg/pn)[c]),"; fraction beyond 5 sigma %.4f"%np.nanmean(abs(z[:,c])>5),"; lag-1 correlation in time %.2f"%np.nanmedian([np.corrcoef(P[:-1,k][g],P[1:,k][g])[0,1] for k in c for g in [np.isfinite(P[:-1,k]+P[1:,k])]]),"; column to column %.2f"%np.nanmedian([np.corrcoef(P[:,k][g],P[:,k+1][g])[0,1] for k in c[:-1] for g in [np.isfinite(P[:,k]+P[:,k+1])]]))
    for th in (5,3,2):
        q=np.where(abs(z)>th,0,P); q=np.where(np.isfinite(q),q,0); D["clip"]=(w,B+q); print("   samples beyond %d sigma taken out: slope"%th,s("clip","box"),"|",s("clip","box","quad"))
