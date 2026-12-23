# python bestfit.py on the daw GPU with the released engine: the arguments are bestfit.py's.
R=/home/imalsky/VULCAN_Project/vulcan-retrieval; H=$R/scratch/survey_checks/exact
cd $R; set -a; . /home/imalsky/VULCAN_Project/.env; set +a
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.92
export PYTHONPATH=$H/rel_vf/src:$H/rel_vj/src:$R/src CUDA_VISIBLE_DEVICES=0 JAX_PLATFORMS=${PLATFORM:-cuda} XLA_PYTHON_CLIENT_PREALLOCATE=false VULCAN3_SOLVER=fast OMP_NUM_THREADS=2 JAX_COMPILATION_CACHE_DIR=$H/jc_bestfit
exec taskset -c 18-21 /home/imalsky/VULCAN_Project/.venv/bin/python -W ignore scratch/survey_checks/bestfit.py "$@"
