#!/bin/bash
# End-to-end injection test of the reduction driver on one visit: NOT RUN YET. Each variant reduces in its own copy
# of code/reduction_pipeline, the way scratch/w166_mayo/run.sh copies it, so the running queue is not touched.
#   run_full.sh prepare TARGET                 download the uncal files once, CRDS references, input tables
#   run_full.sh reduce TARGET VARIANT CPUS     VARIANT: orig, flat200 or structured; CPUS e.g. 40-57
# Writes <W>/<VARIANT>/DONE or FAILED. Stage 5 runs on the science grid only. Then compare Stage5_sci of each
# injected variant with orig: the depth difference per bin against the injected table averaged over the bin.
set -Eeuo pipefail
P=/home/imalsky/VULCAN_Project/sulfur_survey_paper
T=$P/scratch/raw_injection
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export MPLBACKEND=Agg TMPDIR=/home/imalsky/tmp
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mode=$1 t=$2
case $t in
    WASP-166b) prog=2062 obs=3 dets=nrs1 period=5.44354215 ;;
    WASP-15b) prog=3838 obs=4 dets=nrs1+nrs2 period=3.7521 ;;
    *) echo "unknown target $t" >&2; exit 2 ;;
esac
W=$T/full/$t
RAW=$W/raw
SRC=$P/data/inhouse_reductions/$t
newest() { find "$1" -name "$2" -printf '%T@ %p\n' | sort -n | tail -1 | cut -d' ' -f2; }

if [ "$mode" = prepare ]; then
    mkdir -p "$RAW" "$W/tables"
    for i in 1 2 3 4; do
        (cd "$P/code/reduction_pipeline" && "$PY" -E -s query_mast.py $prog $obs "$RAW" download $dets) && break
        [ $i = 4 ] && exit 1
    done
    for det in ${dets//+/ }; do
        f=$(ls "$RAW"/*_${det}_uncal.fits | head -1)
        "$PY" -E -s "$T/cut_uncal.py" refs "$f" > "$W/tables/refs_$det.txt" 2>&1
        "$PY" -E -s "$T/make_tables.py" "$W/tables/$det" "$(newest "$SRC/$det/Stage4_sci" 'S4_*_LCData.h5')"
    done
    exit 0
fi

v=$3 CPUS=$4
V=$W/$v
TREE=$V/tree
D=$TREE/code/reduction_pipeline
R=$TREE/data/inhouse_reductions/$t
LOG=$V/run.log
trap 'date "+%F %T" > "$V/FAILED"' ERR
mkdir -p "$D" "$R/uncal" "$R/logs" "$TREE/data/published_spectra"
cp -r "$P/code/reduction_pipeline/." "$D/"
# nproc obeys OMP_NUM_THREADS, which is 1 here: count the CPUs of the mask without it
ncpu=$(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)
sed -i "s/^ncpu = [0-9]*/ncpu = $ncpu/" "$D/targets.toml"
ln -sfn "$P/data/published_spectra/pass_bar_references" "$TREE/data/published_spectra/pass_bar_references"
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
for det in ${dets//+/ }; do
    ref() { grep "^$1 " "$W/tables/refs_$det.txt" | cut -d' ' -f2; }
    s3=$(newest "$SRC/$det/Stage3" 'S3_*_SpecData.h5')
    for f in "$RAW"/*_${det}_uncal.fits; do
        out=$R/uncal/$(basename "$f")
        case $v in
            orig) ln -sfn "$f" "$out" ;;
            flat200|structured)
                tab=$W/tables/$det/flat_200ppm.csv; [ $v = structured ] && tab=$W/tables/$det/structured.csv
                run "$T/inject_uncal.py" "$f" "$out" --depth-table "$tab" --ld-table "$W/tables/$det/ld_quad.csv" \
                    --specdata "$s3" --orbit "$SRC/orbit.json" --detector $det --period $period \
                    --superbias "$(ref superbias)" --linearity "$(ref linearity)" --saturation "$(ref saturation)" \
                    --seed 2062 ;;
            *) echo "unknown variant $v" >&2; exit 2 ;;
        esac
    done
done
say "uncal ready"
cd "$D"
for det in ${dets//+/ }; do
    for st in 1 2 3; do run "$D/reduce.py" "$t" "$det" stage $st; say "$det stage $st done"; done
    rm -rf "$R/$det/Stage1" "$R/$det/Stage2"
    rm -f "$R/uncal/"*_${det}_uncal.fits
    run "$D/reduce.py" "$t" "$det" s4 sci
done
run "$D/white_fit.py" "$t"
run "$D/reduce.py" "$t" s5 sci
date '+%F %T' > "$V/DONE"
