# The figure set of a corrected run, on the CPU: figs.sh output/survey/<case>_corrected/run
R=/home/imalsky/VULCAN_Project/vulcan-retrieval; H=$R/scratch/survey_checks/exact
cd $R; set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export PYTHONPATH=$H/rel_vf/src:$H/rel_vj/src:$R/src JAX_PLATFORMS=cpu OMP_NUM_THREADS=4
rm -f $(dirname $1)/anchor_draws.npz  # figures.py keeps the spectra of an earlier posterior there
exec taskset -c 18-21 /home/imalsky/VULCAN_Project/.venv/bin/python -W ignore scratch/survey_figures/figures.py $1
