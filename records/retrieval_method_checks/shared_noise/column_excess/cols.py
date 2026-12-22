import glob, h5py, numpy as np
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions"
for p in ("HD189733b","HD209458b","WASP-107b","WASP-80b","GJ3470b","WASP-39b"):
    for f in sorted(glob.glob(f"{D}/{p}_F322W2/nrcalong/Stage3/**/*SpecData.h5",recursive=True)):
        h=h5py.File(f); w=h["wave_1d"][:]; x=h["x"][:]
        print(p, h["optspec"].shape, "x", x[0],x[-1], "wave at x=700,1000,1300", np.round(np.interp([700,1000,1300],x,w),5), "bad cols", int(np.sum(np.isnan(np.nanmedian(h["optspec"][::200],0)))), "med e-/int peak", float(np.nanmax(np.nanmedian(h["optspec"][::200],0))))
        if p=="HD189733b": print({k:(v.shape if hasattr(v,'shape') else '') for k,v in h.items()}, dict(h.attrs))
    for f in glob.glob(f"{D}/{p}_F322W2/nrcalong/Stage4_sci/*/ap*/*LCData.h5"):
        h=h5py.File(f); print("  LC", {k:v.shape for k,v in h.items() if hasattr(v,'shape')}); 
        if p=="HD189733b": print({k:v for k,v in h.attrs.items()})
