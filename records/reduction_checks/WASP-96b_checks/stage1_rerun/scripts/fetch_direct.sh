#!/bin/bash
# Fallback download: the MAST portal query of query_mast.py fails (timeouts, "Request failed"), while MAST's file
# endpoint (the URL query_mast.py's astroquery call downloads from) answers. Fetch the two NRS1 files named in the
# production download log, then check size and every FITS checksum with query_mast.py's own function.
set -euo pipefail
T=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/w96_stage1
cd $T/uncal
for seg in 001 002; do
  f=jw04082001001_04101_00001-seg${seg}_nrs1_uncal.fits
  curl -sS --fail --retry 4 --max-time 3600 -o $f "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/$f" &
done
wait
cd $T/frozen/code/reduction_pipeline
/home/imalsky/VULCAN_Project/.eureka-env/bin/python -I -c "
import os, sys
sys.path.insert(0, '.')
from query_mast import checksums_verify
d = '$T/uncal'
for f in sorted(os.listdir(d)):
    p = os.path.join(d, f)
    s = os.path.getsize(p)
    ok = checksums_verify(p)
    print(f, s, 'checksums', ok)
    assert s == 1275137280 and ok, f
print('DOWNLOAD_VERIFIED')
"
echo ok > $T/logs/download.done
