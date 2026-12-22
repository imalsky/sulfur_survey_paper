O=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/soss; X=pipeline_outputs_directory/Stage3/WASP-39_box_spectra_fullres.fits
# score977.sh NAME: old reference files (emul977) against the same variant with ours
for o in 1 2; do for b in lin quad; do echo "== $1 order $o $b"; ORD=$o OMP_NUM_THREADS=1 taskset -c 62 /home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s $O/boot_soss3.py $b old=$O/emul977/$1/$X emulctl=$O/emul/$1/$X 2>/dev/null | grep " old .*emulctl\| old .*_box" | cut -c1-160; done; done
