import glob,numpy as np
from astropy.io import fits
R="/home/imalsky/VULCAN_Project/vulcan-jwst-tool/data/pandeia_data-2026.7-jwst/jwst/niriss/"
for p in ["blaze/jwst_niriss_gr700xd-ord1_speceff_20221003172003.fits","blaze/jwst_niriss_gr700xd-ord2_speceff_20221003172003.fits","blaze/jwst_niriss_gr700xd-ord3_speceff_20221003172003.fits","blaze/jwst_niriss_gr700xd-ord0_speceff_20180424092034.fits","wavepix/jwst_niriss_soss-256-ord3_trace_20160929180722.fits","wavepix/jwst_niriss_soss-256-ord1_trace_20160929180722.fits"]:
    with fits.open(R+p) as h:
        t=h[1].data; print(p.split("/")[1],t.names,len(t)); 
        for k in np.linspace(0,len(t)-1,9).astype(int): print("    ",[round(float(x),4) for x in t[k]])
import sys
sys.path.insert(0,"/home/imalsky/VULCAN_Project/.eureka-env/lib/python3.12/site-packages")
from pastasoss import get_soss_traces
for o in "12":
    q=get_soss_traces(245.798218,o); print(o,len(q.x),[(int(q.x[k]),round(float(q.y[k]),1),round(float(q.wavelength[k]),4)) for k in np.linspace(0,len(q.x)-1,12).astype(int)])
f=glob.glob("/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/WASP-96b_SOSS/exotedrf/secondpass/*/Stage3/*fullres.fits")[0]
with fits.open(f) as h: h.info()
with fits.open("/home/imalsky/VULCAN_Project/vulcan-jwst-tool/data/cdbs/grid/phoenix/phoenixm00/phoenixm00_3900.fits") as h: print(h[1].columns)
