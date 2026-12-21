"""T1b: depth of every detector row (single-row light curves, Stage 3 optspec) for the five visits; change-point scan of a multiplicative step
in 9.0-11.5 um (depth = D(lam) * (1 - s) redward of the change row, D smooth = linear in wavelength fitted jointly)."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
OUT="/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1/"
res = {}
with open(OUT+"t1b_rows.csv","w") as fo:
    fo.write("visit,row,wave_um,depth_ppm,err_ppm,B_over_F\n")
    for key in VISITS:
        with h5py.File(s3file(key), "r") as f:
            op = f["optspec"][:].astype(float); mk = f["optmask"][:].astype(bool); sk=f["skylev"][:].astype(float)
            w = f["wave_1d"][:].astype(float); t = f["time"][:].astype(float); x=f["x"][:]; hw=int(np.ravel(f.attrs["spec_hw"])[0])
        op[mk]=np.nan
        fit=Fitter(t,key)
        white=np.nansum(op[:,(w>5)&(w<10)],1); white/=np.nanmedian(white)
        fill=np.nanmedian(op,0)[None,:]*white[:,None]
        opf=np.where(np.isfinite(op),op,fill)
        D=[];E=[];W=[]
        for i in range(len(w)):
            if not (8.0<=w[i]<=12.0): continue
            d,e,rms=fit.fit(opf[:,i])
            bf=np.nanmedian(sk[:,i]*(2*hw+1))/np.nanmedian(opf[:,i])
            fo.write(f"{key},{x[i]},{w[i]:.4f},{d:.1f},{e:.1f},{bf:.3f}\n")
            D.append(d);E.append(e);W.append(w[i])
        res[key]=(np.array(W),np.array(D),np.array(E))
# change-point scan on rows (wavelength) 8.5-12 um: model  D = (a + b*(lam-10)) * (1 - s*[lam>=lc]); linear LSQ in (a,b) and s via grid-of-s? do nonlinear: for each lc, fit
# D = a + b*dl + c*[lam>=lc]  (additive step, ppm), weighted; report c, err, chi2 gain.
print("change-point scan, additive step c(ppm) in D = a + b*(lam-10) + c*[lam>=lc]; windows 8.5-12.0 um; weighted LSQ with the per-row errors")
for key,(W,D,E) in res.items():
    m=(W>=8.5)&(W<=12.0); W,D,E=W[m],D[m],E[m]
    # inflate errors by sqrt(chi2/dof) of best null (line) fit
    A0=np.vstack([np.ones_like(W),W-10]).T
    c0=np.linalg.lstsq(A0/E[:,None],D/E,rcond=None)[0]; chi0=(((D-A0@c0)/E)**2).sum(); dof=len(W)-2; infl=np.sqrt(chi0/dof)
    best=None; out=[]
    for lc in np.arange(9.0,11.51,0.05):
        step=(W>=lc).astype(float)
        if step.sum()<8 or (1-step).sum()<8: continue
        A=np.vstack([np.ones_like(W),W-10,step]).T
        Aw=A/E[:,None]; cov=np.linalg.inv(Aw.T@Aw)*infl**2; c=cov@(Aw.T@(D/E))/infl**2
        chi=(((D-A@c)/E)**2).sum()
        out.append((lc,c[2],np.sqrt(cov[2,2]),(chi0-chi)/infl**2))
    out=np.array(out); j=np.argmax(out[:,3])
    print(f"{key}: null chi2/dof {chi0/dof:.2f}; best change wavelength {out[j,0]:.2f} um (row-equivalent), step {out[j,1]:+.0f} +- {out[j,2]:.0f} ppm, delta chi2 {out[j,3]:.1f}; "
          f"step at 10.03 um: {out[np.argmin(abs(out[:,0]-10.03))][1]:+.0f} +- {out[np.argmin(abs(out[:,0]-10.03))][2]:.0f}; delta chi2 curve (lc: dchi2) " +
          " ".join(f"{o[0]:.2f}:{o[3]:.1f}" for o in out[::4]))
