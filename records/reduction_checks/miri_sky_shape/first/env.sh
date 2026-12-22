export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
B=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/overnight/w39bg; T=WASP-39b_MIRI_LRS; PY="/home/imalsky/VULCAN_Project/.eureka-env/bin/python -E -s"
red(){ r=$1; shift; taskset -c ${CORES:-60-63} $PY $B/$r/code/reduction_pipeline/reduce.py $T "$@"; }
