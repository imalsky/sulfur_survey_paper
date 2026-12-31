# The figure set of a corrected run, on the CPU: figs.sh output/survey_checks/<case>_corrected/run
# It works in a folder that holds the run's own atmosphere and stellar-flux files (casefiles.py).
R=/home/imalsky/VULCAN_Project/vulcan-retrieval; H=$R/scratch/survey_checks/exact
cd $R; set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export PYTHONPATH=$H/rel_vf/src:$H/rel_vj/src:$R/src JAX_PLATFORMS=cpu OMP_NUM_THREADS=4
rm -f $(dirname $1)/anchor_draws.npz  # figures.py keeps the spectra of an earlier posterior there
W=$(/home/imalsky/VULCAN_Project/.venv/bin/python scratch/survey_checks/casefiles.py $1) || exit 1
cd $W
exec taskset -c 18-21 /home/imalsky/VULCAN_Project/.venv/bin/python -W ignore $R/scratch/survey_figures/figures.py $R/$1
