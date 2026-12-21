"""T1: depth per 0.25 um bin and contrasts around 10 um for the five in-house MIRI visits, one recipe (fixed orbit/LD, line+ramp as the visit's orbit.json)."""
import sys; sys.path.insert(0, "/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1")
import h5py, numpy as np
from lcfit5 import *
edges = np.arange(5.0, 12.51, 0.25)
rows = []
for key in VISITS:
    with h5py.File(s3file(key), "r") as f:
        op = f["optspec"][:].astype(float); mk = f["optmask"][:].astype(bool); sk = f["skylev"][:].astype(float)
        w = f["wave_1d"][:].astype(float); t = f["time"][:].astype(float); hw = int(np.ravel(f.attrs["spec_hw"])[0])
    op[mk] = np.nan
    fit = Fitter(t, key)
    white = np.nansum(op[:, (w > 5) & (w < 10)], 1); white /= np.nanmedian(white)
    fill = np.nanmedian(op, 0)[None, :] * white[:, None]
    opf = np.where(np.isfinite(op), op, fill)
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (w >= lo) & (w < hi)
        if s.sum() == 0: continue
        lc = opf[:, s].sum(1)
        d, e, rms = fit.fit(lc)
        bf = np.nanmedian(sk[:, s].sum(1) * (2 * hw + 1)) / np.nanmedian(lc)
        rows.append((key, lo, hi, int(s.sum()), d, e, rms, bf))
        print(f"{key} {lo:6.2f}-{hi:5.2f} nrow {s.sum():2d} depth {d:8.0f} +- {e:5.0f} rms {rms:6.0f} B/F {bf:6.2f}", flush=True)
import csv
with open("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/miri_mismatches/item1/t1_visits.csv", "w") as fo:
    fo.write("visit,wlo,whi,nrows,depth_ppm,err_ppm,rms_ppm,B_over_F\n")
    for r in rows: fo.write(",".join(str(x) if isinstance(x,(str,int)) else f"{x:.5g}" for x in r)+"\n")
print("\nCONTRASTS (inverse-variance means, diagonal errors); frac = contrast / mean depth of 5-9 um")
for key in VISITS:
    rr = [r for r in rows if r[0] == key]
    def wm(lo, hi):
        sel = [r for r in rr if r[1] >= lo-1e-9 and r[2] <= hi+1e-9]
        d = np.array([r[4] for r in sel]); e = np.array([r[5] for r in sel]); ww = 1/e**2
        return (d*ww).sum()/ww.sum(), ww.sum()**-0.5, np.mean([r[7] for r in sel])
    m59,e59,_ = wm(5,9); m910,e910,b910 = wm(9,10); m1011,e1011,b1011 = wm(10,11); m1015,e1015,_=wm(10,10.5); m1112,e1112,b1112=wm(11,12)
    print(f"{key}: 5-9 {m59:.0f}+-{e59:.0f}; 9-10 {m910:.0f}+-{e910:.0f} (B/F {b910:.2f}); 10-10.5 {m1015:.0f}+-{e1015:.0f}; 10-11 {m1011:.0f}+-{e1011:.0f} (B/F {b1011:.2f}); 11-12 {m1112:.0f}+-{e1112:.0f} (B/F {b1112:.2f})")
    for lab,(m,e) in (("10-11 minus 9-10",(m1011-m910,np.hypot(e1011,e910))),("10-10.5 minus 9-10",(m1015-m910,np.hypot(e1015,e910))),("11-12 minus 9-10",(m1112-m910,np.hypot(e1112,e910)))):
        print(f"    {lab}: {m:+.0f} +- {e:.0f} ppm = {m/m910*100:+.2f} +- {e/m910*100:.2f} % of the 9-10 um depth")
