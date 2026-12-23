#!/bin/bash
# get.sh NAME: download one blank-sky exposure (its first segment), reduce it with red.py beside this file, delete the raw file
W=/home/imalsky/tmp/miri_sky_check; export TMPDIR=/home/imalsky/tmp; H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/records/reduction_checks/miri_sky_shape/first_group_dropped
for n in "$1-seg001" "$1"; do
  [ -e "$W/out_first_dropped/$n.npz" ] && exit 0
  f=$W/dl/${n}_mirimage_uncal.fits
  c=$(curl -s --retry 4 --retry-delay 10 -m 3000 -o "$f" -w "%{http_code}" "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/${n}_mirimage_uncal.fits")
  [ "$c" = 200 ] || { rm -f "$f"; continue; }
  /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I $H/red.py "$n" > "$W/work/$n.log" 2>&1; rm -f "$f"
  grep DONE "$W/work/$n.log" || echo "FAIL $n $(tail -1 $W/work/$n.log)"
  exit 0
done
echo "NOTFOUND $1 $c"
