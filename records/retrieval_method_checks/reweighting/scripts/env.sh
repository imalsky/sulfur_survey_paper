# The survey's shared GH200 environment, read only (as tools/check_nas.pbs loads it).
module purge
module use -a /swbuild/analytix/tools/modulefiles
module load miniconda3/gh2
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pyt2_8_gh
export VULCAN_SCRATCH=/nobackup/$USER/.vulcan
export PYTHONUSERBASE="$VULCAN_SCRATCH/userbase-py$(python -c 'import sys; print("%d.%d" % sys.version_info[:2])')"
export PYTHONDONTWRITEBYTECODE=1
