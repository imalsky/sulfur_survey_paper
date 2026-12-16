"""All JWST observations (any instrument) near WASP-80 and WASP-52, with uncal product sizes. Args: name ra dec."""

import csv, sys, time
from astroquery.mast import Observations

Observations.TIMEOUT = 180
name, ra, dec = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
obs = Observations.query_criteria(obs_collection="JWST", coordinates=f"{ra} {dec}", radius="0.01 deg")
print(name, "JWST obs rows near target:", len(obs))
obs.write(f"cone_{name}_obs.csv", format="csv", overwrite=True)
prods = []
for i, o in enumerate(obs):
    if o["intentType"] != "science" and o["calib_level"] not in (1, 2, 3):
        pass
    time.sleep(0.3)
    try:
        p = Observations.get_product_list(o["obsid"])
    except Exception as e:
        print("product list failed", o["obsid"], e)
        continue
    for row in p:
        prods.append(
            (
                o["obsid"],
                o["obs_id"],
                row["productFilename"],
                row["productSubGroupDescription"],
                row["size"],
                row["dataRights"],
                row["calib_level"],
            )
        )
with open(f"cone_{name}_products.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["obsid", "obs_id", "filename", "subgroup", "size_bytes", "dataRights", "calib_level"])
    w.writerows(prods)
print("products", len(prods))
