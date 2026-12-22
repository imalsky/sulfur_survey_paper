export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; c=50
for p in $PAIRS; do taskset -c $c /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s joint.py ${p%:*} ${p#*:} $SUF > joint_${p%:*}$SUF.log 2>&1 & c=$((c+1)); done; wait; echo done > $MARK
