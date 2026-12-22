set -e; source /home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg/env.sh; P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
for i in $(seq 200); do [ -e $B/S12_DONE ] && break; systemctl --user is-active -q ov3-bg12 || { echo "s12 not running"; exit 1; }; sleep 10; done
[ -e $B/S12_DONE ]
rm -f $B/s12/data/inhouse_reductions/$T/mirimage/Stage1/*/*rateints.fits
for a in a b b2 c d db; do
  mkdir -p $B/$a/data/inhouse_reductions/$T/mirimage; cp -r $B/s12/code $B/$a/; ln -sfn $P/records $B/$a/records; for x in published_spectra reduction_reference_files; do ln -sfn $P/data/$x $B/$a/data/$x; done
  cp $P/data/inhouse_reductions/$T/orbit.json $B/$a/data/inhouse_reductions/$T/
  taskset -c 60-63 $PY $B/mk.py $a; red $a mirimage stage 3; red $a mirimage s4 sci
  rm -r $B/$a/data/inhouse_reductions/$T/mirimage/Stage2; touch $B/$a/DONE4; echo "== $a done $(date)"
done
