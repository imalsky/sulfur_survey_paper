#!/bin/bash
# Stage 1 check of inject_uncal.py on 120 in-transit integrations of one segment of a new mode: cut, inject a flat
# 1 %, run the driver's Stage 1 template (Eureka!) on both, compare the rates (stage1_check.py). SOSS runs the plain
# jwst Stage 1 steps of the SOSS recipe instead (exoTEDRF's group-level 1/f step is not part of the ramp arithmetic).
#   run_stage1_check.sh MODE CPUS WORK      MODE: F322W2, MIRI_LRS or SOSS; WORK: an empty work folder
# Writes WORK/check.log and DONE or FAILED.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
TEDRF_PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
TPL=$P/code/reduction_pipeline/templates
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mode=$1 CPUS=$2 T=$3
FIRST_COUNT=120  # at least 100 (min_file_integrations of MIRI), so jump takes the sigma-clip path of a full segment
# segment, first integration (0-based in the file, mid-transit inside), detector, Stage 3 dispersion window,
# cross-dispersion window, catalogue orbit (targets.toml: t0 BJD_TDB, period d, a/R*, inc deg, Rp/R*)
case $mode in
    F322W2) t=HD209458b_F322W2 seg=jw01274002001_04103_00001-seg009_nrcalong_uncal.fits first=75 det=nrcalong
            x0=15 x1=1709 xd0=5 xd1=64 orb="2451659.93742 3.52474859 8.81 86.71 0.12086" ;;
    MIRI_LRS) t=WASP-80b_MIRI_LRS seg=jw01177001001_04103_00001-seg005_mirimage_uncal.fits first=0 det=mirimage
            x0=140 x1=393 xd0=11 xd1=60 orb="2456487.425006 3.06785234 12.63 89.02 0.17137" ;;
    SOSS) t=WASP-39b_SOSS seg=jw01366001001_04101_00001-seg003_nis_uncal.fits first=0 det=order1
            x0=4 x1=2044 xd0=0 xd1=252 orb="2455342.96913 4.0552941 11.39 87.32 0.1457"
            # both orders, at the production first pass's centroids (soss_trace_rows.py)
            cen=$(find "$P/data/inhouse_reductions/$t/exotedrf/firstpass" -name '*_centroids.csv' | head -1)
            export CRDS_CONTEXT=jwst_1293.pmap ;;  # targets.toml [defaults.SOSS] crds_context
    *) echo "unknown mode $mode" >&2; exit 2 ;;
esac
read -r t0 period a_rs inc rp <<< "$orb"
LOG=$T/check.log
mkdir -p "$T/orig/uncal" "$T/inj/uncal" "$T/inputs"
rm -f "$T/DONE" "$T/FAILED"
trap 'date "+%F %T" > "$T/FAILED"' ERR
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
[ -f "$T/orig/uncal/$seg" ] || run "$HERE/cut_uncal.py" cut "$P/data/inhouse_reductions/$t/uncal/$seg" "$T/orig/uncal/$seg" $first $FIRST_COUNT
REFS=$(taskset -c "$CPUS" "$PY" -E -s -c "
import sys
import crds
from jwst import datamodels
with datamodels.open(sys.argv[1]) as m:
    p = m.get_crds_parameters()
r = crds.getreferences(p, reftypes=['linearity', 'saturation', 'superbias'], observatory='jwst')
print(' '.join(f'{k}={v}' for k, v in sorted(r.items())))" "$T/orig/uncal/$seg")
say "references: $REFS"
get() { tr ' ' '\n' <<< "$REFS" | grep "^$1=" | cut -d= -f2; }
SB=$(get superbias); case $SB in *.fits) SBARG="--superbias $SB" ;; *) SBARG= ;; esac
dets=$det specs="$T/inputs/specdata.h5" trace=
if [ "$mode" = SOSS ]; then
    run "$HERE/soss_trace_rows.py" "$cen" "$T/inputs/trace_rows.csv"
    dets="order1 order2" specs="$specs $specs" trace="$T/inputs/trace_rows.csv"
fi
run "$HERE/stage1_check.py" inputs "$T/inputs" $x0 $x1 "${dets// /,}" "$($PY -c "print($t0 - 2400000.5)")" $a_rs $inc $rp
rm -f "$T/inj/uncal/"*
run "$HERE/inject_uncal.py" "$T/orig/uncal/$seg" "$T/inj/uncal/$seg" --depth-table "$T/inputs/flat_1pct.csv" \
    --ld-table "$T/inputs/ld.csv" --specdata $specs --orbit "$T/inputs/orbit.json" --detector $dets \
    --period $period $SBARG --linearity "$(get linearity)" --saturation "$(get saturation)" --seed 2062 \
    --xd-window $xd0 $xd1 ${trace:+--trace-rows "$trace"}
say "injection done"
ncpu=$(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)
for v in orig inj; do
    rm -rf "$T/$v/out"
    if [ "$mode" = SOSS ]; then
        mkdir -p "$T/$v/out"
        (cd "$T/$v" && taskset -c "$CPUS" "$TEDRF_PY" -E -s -c "
import sys
from jwst.pipeline import Detector1Pipeline
# the SOSS recipe's jwst steps (templates/SOSS/run_DMS.yaml): dark current and jump skipped here
Detector1Pipeline.call(sys.argv[1], output_dir='out', save_results=True,
    steps={'dark_current': {'skip': True}, 'jump': {'skip': True}, 'persistence': {'skip': True}})
" "uncal/$seg" >> "$LOG" 2>&1)
    else
        mkdir -p "$T/$v/ecf"
        tpl=nircam; [ "$mode" = MIRI_LRS ] && tpl=miri
        "$PY" -E -s -c "
import string, sys
from pathlib import Path
v = dict(detector=sys.argv[2], ncpu=sys.argv[3], ignore_low='None', min_file_integrations='100',
         topdir=sys.argv[4] + '/', inputdir='uncal/', outputdir='out/')
Path(sys.argv[5]).write_text(string.Template(Path(sys.argv[1]).read_text()).substitute(v))
" "$TPL/$tpl/S1.ecf" $det $ncpu "$T/$v" "$T/$v/ecf/S1_check_$det.ecf"
        (cd "$T/$v" && taskset -c "$CPUS" "$PY" -E -s -c "from eureka.S1_detector_processing.s1_process import rampfitJWST; rampfitJWST('check_$det', ecf_path='$T/$v/ecf/')" >> "$LOG" 2>&1)
    fi
    say "stage 1 $v done"
done
r0=$(find "$T/orig/out" -name '*rateints.fits' | head -1)
r1=$(find "$T/inj/out" -name '*rateints.fits' | head -1)
run "$HERE/stage1_check.py" compare "$r0" "$r1" "$T/orig/uncal/$seg" "$T/inj/uncal/${seg%.fits}_injected_columns.csv" \
    "$T/inputs/orbit.json" $period $xd0 $xd1 $trace
grep -A20 "^$det:" "$LOG" > "$T/result.txt" || true
date '+%F %T' > "$T/DONE"
