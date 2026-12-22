# Environment of every rerun step: the queue's CRDS cache and context (queue.sh top), threads within the CPU set.
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export CRDS_READONLY_CACHE=1
export OMP_NUM_THREADS=${NT:-9} MKL_NUM_THREADS=${NT:-9} OPENBLAS_NUM_THREADS=${NT:-9} NUMEXPR_NUM_THREADS=${NT:-9}
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
