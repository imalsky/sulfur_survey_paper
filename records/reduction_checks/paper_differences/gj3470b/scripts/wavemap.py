"""Wavelength of each column along the trace (row from the item2 fixed trace) under CRDS context 1093
(specwcs 0060, distortion 0168: Beatty et al.'s Eureka! context) and 1535 (ours), from AssignWcs on a zero cube
carrying segment 1's metadata. Writes logs/wavemap.csv and compares with our production Stage 3 wave_1d."""
import glob
import numpy as np
import xarray as xr
from jwst import datamodels
from jwst.assign_wcs import AssignWcsStep
import crds
UNC = "/scratch/imalsky/parked_uncal/GJ3470b_F322W2/uncal/jw01185016001_04103_00001-seg001_nrcalong_uncal.fits"
TR = np.load("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/nircam_miri_diffs/item2/spectra/state/trace.npy")
PROD = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/GJ3470b_F322W2"
r = datamodels.RampModel(UNC)
cube = datamodels.CubeModel((1, 256, 2048))
cube.update(r)
cube.meta = r.meta
r.close()
out = {}
for ctx, spec, dist in (("1093", "jwst_nircam_specwcs_0060.asdf", "jwst_nircam_distortion_0168.asdf"),
                        ("1535", "jwst_nircam_specwcs_0259.asdf", "jwst_nircam_distortion_0259.asdf")):
    paths = crds.api.dump_references(f"jwst_{ctx}.pmap", [spec, dist])
    m = AssignWcsStep.call(cube.copy(), override_specwcs=paths[spec], override_distortion=paths[dist])
    x = np.arange(2048.0)
    print(m.meta.wcs.input_frame.axes_names, m.meta.wcs.output_frame.axes_names); w = m.meta.wcs(x, TR, np.ones(2048))[2]
    out[ctx] = np.asarray(w)
    m.close()
d = xr.open_dataset(glob.glob(f"{PROD}/nrcalong/Stage3/*/ap9_bg14/*SpecData.h5")[0], engine="h5netcdf")
wp = d.wave_1d.values; xp = d.x.values if "x" in d else np.arange(15, 15 + len(wp))
d.close()
cols = np.arange(15, 15 + len(wp))
print("production wave_1d vs 1535 map at trace: max |diff|", np.nanmax(np.abs(wp - out["1535"][cols])) * 1e4, "1e-4 um")
dw = out["1093"][cols] - out["1535"][cols]
for c in (15, 300, 600, 900, 1200, 1500, 1708):
    print(f"col {c}: 1535 {out['1535'][c]:.5f} 1093 {out['1093'][c]:.5f} diff {(out['1093'][c]-out['1535'][c])*1e3:+.3f} nm")
np.savetxt("/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/item3/logs/wavemap.csv",
           np.column_stack([cols, wp, out["1535"][cols], out["1093"][cols]]), delimiter=",", header="col,prod_wave_1d,wave_1535,wave_1093", comments="")
