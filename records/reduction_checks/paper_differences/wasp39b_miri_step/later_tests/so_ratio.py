import numpy as np,glob
Z="/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/published_spectra/raw/zenodo_10055845_WASP-39b_MIRI_Powell/unpacked/miri_lrs_zenodo/miri_lrs_zenodo/Figure4_PhotochemicalModels/mixing_ratio_data/Moses/"
for f in sorted(glob.glob(Z+"kin*")):
    L=open(f).read().split("\n"); h=L[0].split(); a=np.array([[float(v) for v in l.split()] for l in L[1:] if len(l.split())==len(h)]); p,so,s2=a[:,0],a[:,h.index("SO")],a[:,h.index("SO2")]
    col=lambda P:(np.trapz(np.where(p<P,so,0),p),np.trapz(np.where(p<P,s2,0),p)); print(f.split("/")[-1],"column SO/SO2 above 0.1, 1, 10 mbar:",[round(float(np.divide(*col(P))),2) for P in (1e-4,1e-3,1e-2)])
