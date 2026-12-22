#!/bin/bash
# Prepare the shared-noise test beside the production tree, on cghfe01 or cghfe02, from the activated run environment:
#     bash deploy.sh PACKAGE_DIR
# Clones the three packages at the control run's commits into a new root, patches vulcan-retrieval, links the opacity
# data and stops at the first mismatch with the control. It changes nothing in production and submits nothing.
set -euo pipefail
PACKAGE="$(cd -- "${1:?the folder this package was copied to}" && pwd -P)"
PROD=/nobackup/imalsky/VULCAN_W39b_HPC
ROOT=/nobackup/imalsky/VULCAN_shared_noise
CONTROL="${PROD}/vulcan-retrieval/output/survey/hd189733b_all_nautilus"
NAME=hd189733b_all_shared_noise
RETRIEVAL=624654b9bff6cd4411576b35be78cf1bac2d9e16
VULCAN3=97a26ed35d0cc749bc93cce4272f0a47f0900764
FORWARD=dbcb1fec69b0bb5fac98ff6b2a29299806a40f13

(cd "${PACKAGE}" && sha256sum --quiet --check SHA256SUMS)
[ ! -e "${ROOT}" ] || { echo "ERROR: ${ROOT} exists: look at it first"; exit 1; }
trap 'echo "ERROR: deploy.sh stopped at line ${LINENO}; do not submit from ${ROOT}"' ERR
mkdir -p "${ROOT}"
clone() { git clone --quiet "${PROD}/$1" "${ROOT}/$1"; git -C "${ROOT}/$1" checkout --quiet --detach "$2"; }
clone vulcan-retrieval "${RETRIEVAL}"
clone VULCAN-JAX "${VULCAN3}"
clone vulcan-forward "${FORWARD}"
cd "${ROOT}/vulcan-retrieval"
git apply "${PACKAGE}/shared_noise.patch"
cp "${PACKAGE}/runs/survey/${NAME}.yaml" runs/survey/
cp -r "${PACKAGE}/data/survey/hd189b_shared_noise" data/survey/
ln -s "${PROD}/vulcan-retrieval/data/exomolop" "${PROD}/vulcan-retrieval/data/opacity_cache" data/
python "${PACKAGE}/check_inputs.py" "${CONTROL}" "${ROOT}" "${NAME}"

ENVIRONMENT="export VULCAN_PROJECT_ROOT=${ROOT} PYTHONPATH=${ROOT}/vulcan-retrieval/src:${ROOT}/VULCAN-JAX/src:${ROOT}/vulcan-forward/src"
eval "${ENVIRONMENT}"
python -c "
import importlib.util as u, pathlib, sys
for p in ('retrieval_framework', 'vulcan3', 'vulcan_forward'):
    f = pathlib.Path(u.find_spec(p).origin).resolve()
    if pathlib.Path('${ROOT}').resolve() not in f.parents: sys.exit(f'{p} would load from {f}')"
python tools/submit.py "runs/survey/${NAME}.yaml" --queue gpu_normal --dry-run
cat <<TXT
Ready. To submit (PBS_GROUP set), one GH200 node, at most 24 h:
  cd ${ROOT}/vulcan-retrieval
  ${ENVIRONMENT}
  python tools/submit.py runs/survey/${NAME}.yaml --queue gpu_normal
The control needed two jobs, so expect to resume. When the log ends with "stopped at the wall budget":
  python tools/submit.py runs/survey/${NAME}.yaml --queue gpu_normal --resume
TXT
