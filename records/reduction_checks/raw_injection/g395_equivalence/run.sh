#!/bin/bash
# The generalized inject_uncal.py against the original (G395 only) on one cut NIRSpec G395H nrs1 segment:
# the same placeholder inputs, the same seed; the injected SCI cubes must be identical.
set -Eeuo pipefail
W=/home/imalsky/VULCAN_Project/sulfur_survey_paper/scratch/par/injection
NEW=$W/records_new/reduction_checks/raw_injection
OLD=$W/pristine_records
T=$W/work/g395eq
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
SEG=jw05924008001_04101_00001-seg002_nrs1_uncal.fits
SRC=/home/imalsky/VULCAN_Project/sulfur_survey_paper/data/inhouse_reductions/HAT-P-1b/uncal/$SEG
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 TMPDIR=/home/imalsky/tmp
CPUS=$1
run() { taskset -c "$CPUS" "$PY" -E -s "$@"; }
mkdir -p "$T/in" "$T/old" "$T/new"
[ -f "$T/in/$SEG" ] || run "$OLD/cut_uncal.py" cut "$SRC" "$T/in/$SEG" 0 60
# placeholder orbit: mid-transit at the cut's middle integration, so every injected integration is in transit
T0=$(run - "$T/in/$SEG" <<'EOF'
import sys
from astropy.io import fits
t = fits.getdata(sys.argv[1], "INT_TIMES")["int_mid_BJD_TDB"]
print(f"{t[len(t) // 2]:.6f}")  # INT_TIMES holds BJD_TDB - 2400000.5
EOF
)
run "$NEW/stage1_check.py" inputs "$T/inputs" 600 2040 nrs1 "$T0" 10.0 86.0 0.118
run "$OLD/cut_uncal.py" refs "$T/in/$SEG" > "$T/refs.txt" 2>&1
get() { grep "^$1 " "$T/refs.txt" | cut -d' ' -f2; }
args=(--depth-table "$T/inputs/flat_1pct.csv" --ld-table "$T/inputs/ld.csv" --specdata "$T/inputs/specdata.h5"
      --orbit "$T/inputs/orbit.json" --detector nrs1 --period 4.46529976 --superbias "$(get superbias)"
      --linearity "$(get linearity)" --saturation "$(get saturation)" --seed 2062)
run "$OLD/inject_uncal.py" "$T/in/$SEG" "$T/old/$SEG" "${args[@]}"
run "$NEW/inject_uncal.py" "$T/in/$SEG" "$T/new/$SEG" "${args[@]}"
run - "$T/in/$SEG" "$T/old/$SEG" "$T/new/$SEG" <<'EOF'
import sys
import numpy as np
from astropy.io import fits
a, b, c = (fits.getdata(p, "SCI") for p in sys.argv[1:4])
print(f"changed by the original tool {np.count_nonzero(a != b)}, by the new tool {np.count_nonzero(a != c)}; "
      f"old and new differ in {np.count_nonzero(b != c)} values; identical: {np.array_equal(b, c)}")
EOF
date '+%F %T' > "$T/DONE"
