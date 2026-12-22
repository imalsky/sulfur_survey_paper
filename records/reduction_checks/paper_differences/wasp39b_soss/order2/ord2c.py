"""Column-additive test: the difference ours - box in counts, order 2 against order 1 in the same detector columns and integrations."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0])
with fits.open("emul7/paper_badpix/crds_wl.fits") as f: o1=f[3].data.astype(float); o1=o1 if o1.shape[1]==2048 else o1.T
E={}
for n in ("box","atoca"):
    with h5py.File(f"{S3.S}/supreme-SPOON_{n}_stellar_spectra.h5") as h: E[n]=h["flux_order_1"][()].astype(float)
w=D["box"][0]; c=np.flatnonzero((w>=lo[0])&(w<hi[-1])); oot=np.r_[0:180,410:nt]; print("columns",c.min(),c.max())
S0=np.nanmedian(np.nanmedian(D["box"][1][oot][:,c],0)/np.nanmedian(D["ours"][1][oot][:,c],0)); O2=D["ours"][1]*S0; S1=np.nanmedian(np.nanmedian(E["box"][oot][:,c],0)/np.nanmedian(o1[oot][:,c],0)); O1=o1*S1; print("scale order2",S0,"order1",S1)
F1=np.nanmedian(E["box"][oot],0); F2=np.nanmedian(D["box"][1][oot],0); print("order1/order2 flux",np.nanmedian((F1/F2)[c]))
r=np.nanmedian(O2[oot],0)/F2; print("static flux ratio order 2, %",[(round(a,2),round(float(100*np.nanmedian(r[(w>=a)&(w<a+.03)])-100),3)) for a in np.arange(.63,.86,.03)])
sets={"ours-box":(O1-E["box"],O2-D["box"][1]),"atoca-box":(E["atoca"]-E["box"],D["atoca"][1]-D["box"][1]),"ours-atoca":(O1-E["atoca"],O2-D["atoca"][1])}
def hp(a):
    a=a[:,c]; a=a-np.nanmedian(a,0); s=1.4826*np.nanmedian(abs(a),0); return np.where(abs(a)>5*s,np.nan,a)
for n,(a,b) in sets.items():
    A,B=hp(a),hp(b); g=np.isfinite(A)&np.isfinite(B); print(n,"rms counts order1 %.1f order2 %.1f, correlation %.3f, slope of order2 on order1 %.3f"%(A[g].std(),B[g].std(),np.corrcoef(A[g],B[g])[0,1],(A[g]*B[g]).sum()/(A[g]**2).sum()))
    aa=np.array([np.nanmean(A[i:i+20],0) for i in range(0,520,20)]); bb=np.array([np.nanmean(B[i:i+20],0) for i in range(0,520,20)]); g=np.isfinite(aa)&np.isfinite(bb); print("    20-integration means: correlation %.3f slope %.3f"%(np.corrcoef(aa[g],bb[g])[0,1],(aa[g]*bb[g]).sum()/(aa[g]**2).sum()))
idx=X.blocks(nt,20,1500,np.random.default_rng(3))
def add(name,base,d): D[name]=(D["box"][0],D[base][1]+d)
fill=lambda a:np.where(np.isfinite(a),a,0)
O1c=fill(np.where(np.isfinite(O1-E["box"]),O1-E["box"]-0,0))
# remove from ours (in ERS counts) the order 1 difference of the same column, relative to its own out-of-transit level
D["oursE"]=(w,O2); dd=fill(O1-E["box"]); dd=dd-np.median(dd[oot],0); D["ours-o1"]=(w,O2-dd); da=fill(E["atoca"]-E["box"]); da=da-np.median(da[oot],0); D["atoca-o1"]=(w,D["atoca"][1]-da)
for kind in ("lin","quad","paper"):
    for a in ("oursE","ours-o1","atoca","atoca-o1"): q=score(a,"box",kind,"R100",idx); print("%-6s %-9s - box  slope %+5.0f +- %3.0f (%+.1f) mean %+5.1f +- %.1f"%(kind,a,q[0],q[1].std(),q[0]/q[1].std(),q[2],q[3].std()))
