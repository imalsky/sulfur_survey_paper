#!/bin/bash
set -uo pipefail
CPUS=56-63; O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w107miri; PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
root=$O/box/hot; D=$root/code/reduction_pipeline; T=WASP-107b_MIRI_LRS; top=$root/data/inhouse_reductions/$T
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap TMPDIR=/home/imalsky/tmp MPLBACKEND=Agg OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
cd $D; fail() { echo "FAILED $1"; touch $root/FAILED; exit 1; }
rm -f $root/DONE $root/FAILED
if [ ! -e $root/S12DONE ]; then taskset -c $CPUS $PY -E -s $O/s1_over.py $D $T mirimage || fail s1; taskset -c $CPUS $PY -E -s $D/reduce.py $T mirimage stage 2 || fail s2; find $top/mirimage/Stage1 -name "*rateints.fits" -delete; touch $root/S12DONE; fi
for h in ${MODES:-none int5 med5 int3 box5}; do
  export HOT=$h; taskset -c $CPUS $PY -E -s $O/s3_hot.py $D $T mirimage || fail s3$h
  taskset -c $CPUS $PY -E -s $D/reduce.py $T mirimage s4 pub || fail s4$h
  q=$O/box/hot_$h/data/inhouse_reductions/$T/mirimage; mkdir -p $q; mv $top/mirimage/Stage4_pub $q/; rm -rf $top/mirimage/Stage3; echo "mode $h done $(date)"
done
find $top/mirimage/Stage2 -name "*calints.fits" -delete; touch $root/DONE
