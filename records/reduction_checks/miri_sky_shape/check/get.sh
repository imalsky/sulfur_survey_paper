#!/bin/bash
# get.sh NAME: download (trying NAME then NAME-seg001), reduce, delete
W=/home/imalsky/tmp/miri_sky_check; export TMPDIR=/home/imalsky/tmp; cd $W/work
for n in "$1" "$1-seg001"; do
  [ -e "$W/out/$n.npz" ] && exit 0
  f=$W/dl/${n}_mirimage_uncal.fits
  c=$(curl -s --retry 4 --retry-delay 10 -m 3000 -o "$f" -w "%{http_code}" "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/${n}_mirimage_uncal.fits")
  if [ "$c" = 200 ]; then
    /home/imalsky/VULCAN_Project/.eureka-env/bin/python -I $W/code/red.py "$n" > "$W/work/$n.log" 2>&1; rm -f "$f"
    grep DONE "$W/work/$n.log" || echo "FAIL $n $(tail -1 $W/work/$n.log)"
    exit 0
  fi
  rm -f "$f"
done
echo "NOTFOUND $1 $c"
