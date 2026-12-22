#!/bin/bash
# one bin of SPARTA 5ab16f9 extract_transit_limited.py: LO_NM
H=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/hd209_errors
lo=$1; hi=$((lo+40)); d=$H/b4/bin_$lo
mkdir -p $d; cd $d
ln -sf $H/work/data.pkl data.pkl; ln -sf $H/b4/limb_dark.txt limb_dark.txt
[ -f result.txt ] && exit 0
PYTHONPATH=$H/code:$H/b4/shim /home/imalsky/VULCAN_Project/.eureka-env/bin/python -s $H/code/extract_transit_limited.py $H/b4/hd209.cfg $lo $hi -e 990 --burn-in-runs 1000 --production-runs 1000 -o chain > log.txt 2>&1 || echo "bin $lo failed" >> $H/b4/fail.txt
rm -f chain/burnin*_chain.npy chain/burnin*_lnprob.npy lightcurves.txt
