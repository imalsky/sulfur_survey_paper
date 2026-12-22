"""Order 2 with the October 2022 supreme-SPOON source in full (group 1/f without a trace mask, their fill), CRDS position."""
exec(open("ord2.py").read().split('if __name__=="__main__":')[0]); w=D["box"][0]; idx=X.blocks(nt,20,1500,np.random.default_rng(3))
with fits.open("emul8/full/crds.fits") as f: a=f[7].data.astype(float); D["full"]=(w,a if a.shape[1]==2048 else a.T)
for k in ("lin","quad","paper"):
    for b in ("box","atoca","ours"): q=score("full",b,k,"R100",idx); print("%-6s full - %-6s slope %+5.0f +- %3.0f (%+.1f) mean %+5.1f +- %.1f"%(k,b,q[0],q[1].std(),q[0]/q[1].std(),q[2],q[3].std()))
sd=lambda n:np.nanmedian([1.4826*np.nanmedian(abs(np.diff(lc(D[n][1],i))))/2**.5*1e6 for _,i in units(w,"R100")]); print("point scatter of the 25 bins, ppm",{n:round(float(sd(n))) for n in ("full","ours","box","atoca")})
