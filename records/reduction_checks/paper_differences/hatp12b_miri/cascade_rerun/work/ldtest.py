import time,sys
from exotethys import sail
S='/scratch/imalsky/h12_cascade/storage/exoplanet_data/exotethys/'
t=time.time()
d={'output_path':['/scratch/imalsky/h12_cascade/results'],'calculation_type':['individual'],'stellar_models_grid':[sys.argv[1]],'limb_darkening_laws':['quadratic'],'passbands':['MIRILRS_P750L'],'wavelength_bins_path':[S+'wavelength_bins/'],'wavelength_bins_files':['MIRILRS_P750L_wavelength_bins.txt'],'target_names':['h'],'star_effective_temperature':[4650.],'star_log_gravity':[4.61],'star_metallicity':[float(sys.argv[2])],'targets_path':[''],'passbands_ext':['.pass'],'passbands_path':[S+'passbands/'],'user_output':['basic']}
r=sail.process_configuration(d); o=r[0]
for k,v in o['target']['h']['passbands'].items(): print(k,v['quadratic']['coefficients'])
print(time.time()-t)
