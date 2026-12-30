"""Check that the pinned references' (rp/rs)^2 equal the archive table depths (PL_TRANDEP, %), row by row."""
import glob, numpy as np, pandas as pd
P = "/home/imalsky/VULCAN_Project/sulfur_survey_paper/"
for name, tbl, ref in (("HAT-P-12b CASCADe", "HAT_P_12_b_3.10993_6155_1.tbl", "HAT-P-12b/MIRI_LRS_Heinke_pinned.csv"),
                       ("WASP-107b Dyrek Eureka!", "WASP_107_b_3.12045_5285_1.tbl", "WASP-107b/MIRI_LRS_Dyrek_pinned.csv")):
    f = glob.glob(P + "records/published_spectra/raw/**/" + tbl, recursive=True)[0]
    from astropy.io import ascii
    t = ascii.read(f, format="ipac").to_pandas()
    dep = t["PL_TRANDEP"].astype(float).to_numpy() / 100
    r = pd.read_csv(P + "records/published_spectra/pass_bar_references/" + ref)
    d = r["rp/rs"].to_numpy() ** 2
    # match each reference row to the nearest table depth
    m = [np.min(np.abs(dep - x)) * 1e6 for x in d]
    print(name, f, "rows", len(r), "max |ref depth - nearest table depth| ppm", round(max(m), 3))
