import glob
from astropy.io import fits
D="/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/"
for v in ["HAT-P-12b","WASP-107b","WASP-39b","WASP-96b","WASP-166b","TOI-1130b"]:
    f=sorted(glob.glob(D+v+"_SOSS/uncal/*seg001*uncal.fits")) or sorted(glob.glob(D+v+"_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage1/*seg001*pixelflags.fits"))
    g=glob.glob(D+v+"_SOSS/exotedrf/firstpass/pipeline_outputs_directory/Stage2/*deepframe.fits")
    print("==",v,f)
    with fits.open(f[0]) as h:
        for e in h[:2]:
            for k in "TARGNAME TARG_RA TARG_DEC PROP_RA PROP_DEC MU_RA MU_DEC PWCPOS FILTER PUPIL DATE-OBS EXPSTART SUBARRAY SUBSTRT1 SUBSTRT2 PA_V3 GS_V3_PA RA_V1 PA_APER ROLL_REF V3I_YANG VPARITY V2_REF V3_REF RA_REF DEC_REF XOFFSET YOFFSET NGROUPS EFFINTTM APERNAME".split():
                if k in e.header: print("  ",k,e.header[k],end=";")
        print()
    with fits.open(g[0]) as h: h.info()
