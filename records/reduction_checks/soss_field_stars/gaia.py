"""Gaia DR3 sources within 3 arcmin of each host (coordinates from the public catalogue names' positions), one CSV per host."""
import sys, time, warnings
warnings.filterwarnings("ignore")
from astroquery.gaia import Gaia
O=sys.argv[1]
H={"HAT-P-12":(209.3885,43.4933),"WASP-107":(188.3863,-10.1462),"WASP-39":(217.3266,-3.4445),"WASP-96":(1.0466,-47.3606),"WASP-166":(144.8750,-20.9824),"TOI-1130":(286.3760,-41.4377),
"HAT-P-26":(213.1566,4.0594),"HAT-P-30":(123.9502,5.8369),"HAT-P-1":(344.4454,38.6749),"NGTS-2":(215.1235,-31.2024),"WASP-15":(208.9278,-32.1597),"WASP-127":(160.5588,-3.8350),"WASP-94A":(313.7833,-34.1355),
"HD189733":(300.1821,22.7097),"HD209458":(330.7950,18.8843),"WASP-80":(303.1669,-2.1442),"GJ3470":(119.7735,15.3912)}
import os
for n,(r,d) in H.items():
    if os.path.exists(f"{O}/gaia_{n}.csv"): continue
    q=f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff_gspphot,logg_gspphot,mh_gspphot,ruwe
    FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r},{d},{4/60 if n in ('HAT-P-12','WASP-107','WASP-39','WASP-96','WASP-166','TOI-1130') else 2.5/60}))"""
    for k in range(4):
        try:
            t=Gaia.launch_job(q).get_results(); break
        except Exception as e: print(n,'retry',e); time.sleep(5)
    t.write(f"{O}/gaia_{n}.csv",format="csv",overwrite=True)
    t.sort("phot_g_mean_mag"); b=t[0]; print(n,len(t),"brightest G",b["phot_g_mean_mag"],b["ra"],b["dec"],flush=True); time.sleep(1)
