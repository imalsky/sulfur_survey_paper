#!/bin/bash
# End-to-end injection test of one visit of a new mode (NIRCam grism, MIRI LRS, NIRISS SOSS), against the
# production reduction of the same visit made by the same driver revision (the unchanged run). The injected visit
# is reduced by a copy of the driver (DRIVER, the paper folder's code/ at that revision) under the target
# <visit>_inj, a copy of the visit's targets.toml table, so it writes data/inhouse_reductions/<visit>_inj/.
#   run_inj.sh PHASE MODE CPUS DRIVER OUT
# MODE: F322W2, MIRI_LRS or SOSS. OUT: this mode's results folder. PHASE, run in this order, each its own job:
#   inject     tables from the production Stage 4 (make_tables.py), CRDS references, the injected uncal files
#   stage123   Stages 1-3 (SOSS: soss_stage123.py), then Stages 1-2 and the injected uncal files deleted
#   s4white    Stage 4 on the science grid, white-light fit
#   s5         Stage 5 on the science grid
#   compare    both spectra exported, compare_injection.py per detector
# Writes OUT/<PHASE>.DONE or OUT/<PHASE>.FAILED and appends to OUT/run.log.
set -Eeuo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PY=/home/imalsky/VULCAN_Project/.eureka-env/bin/python
TEDRF_PY=/home/imalsky/VULCAN_Project/.exotedrf-env-baseline/bin/python
phase=$1 mode=$2 CPUS=$3 DRIVER=$4 OUT=$5
D=$DRIVER/code/reduction_pipeline
N=$(env -u OMP_NUM_THREADS taskset -c "$CPUS" nproc)
# the production run's environment (scratch/frozen/run_target.sh)
export CRDS_PATH=/scratch/imalsky/crds_cache CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
export OMP_NUM_THREADS=$N MKL_NUM_THREADS=$N OPENBLAS_NUM_THREADS=$N NUMEXPR_NUM_THREADS=$N MPLBACKEND=Agg
export TMPDIR=/home/imalsky/tmp
# visit, detectors, orbital period (targets.toml), cross-dispersion window of the trace search and reference
# (targets.toml ywindow of F322W2, xwindow of MIRI LRS; SOSS: every row but the top four reference rows)
BATCH=1000  # segments per Stage 1-2 call: every segment at once
case $mode in
    # F322W2: Stages 1-2 two segments at a time (stage123); its Stage 1 and 2 files are 25 and 30 GB a visit
    F322W2) t=HD209458b_F322W2 dets="nrcalong" period=3.52474859 xd="5 64" table=F322W2 BATCH=2 ;;
    MIRI_LRS) t=WASP-80b_MIRI_LRS dets="mirimage" period=3.06785234 xd="11 60" table=MIRI_LRS ;;
    SOSS) t=WASP-39b_SOSS dets="order1 order2" period=4.0552941 xd="0 252" table=SOSS ;;
    *) echo "unknown mode $mode" >&2; exit 2 ;;
esac
PROD=$DRIVER/data/inhouse_reductions/$t  # DRIVER/data links to the paper folder's data
R=$DRIVER/data/inhouse_reductions/${t}_inj
# The injected uncal files live on the other file system (R/uncal links there), to keep the home quota's floor.
STORE=/scratch/imalsky/raw_injection_uncal/$t
LOG=$OUT/run.log
mkdir -p "$OUT/tables"
rm -f "$OUT/$phase.DONE" "$OUT/$phase.FAILED"
trap 'date "+%F %T" > "$OUT/$phase.FAILED"' ERR
say() { echo "$(date '+%F %T') $*" >> "$LOG"; }
run() { taskset -c "$CPUS" "$PY" -E -s "$@" >> "$LOG" 2>&1; }
newest() { find "$1" -name "$2" -printf '%T@ %p\n' | sort -n | tail -1 | cut -d' ' -f2; }
say "phase $phase on CPUs $CPUS ($N), driver $D"
cd "$D"
case $phase in
inject)
    [ ! -e "$R" ] || { say "$R exists: move it aside"; exit 2; }
    lcs= specs=
    for det in $dets; do
        lcs="$lcs $(newest "$PROD/$det/Stage4_sci" 'S4_*_LCData.h5')"
        specs="$specs $(newest "$PROD/$det/Stage3" 'S3_*_SpecData.h5')"
    done
    run "$HERE/make_tables.py" "$OUT/tables" "$table" $lcs
    trace=
    if [ "$mode" = SOSS ]; then
        export CRDS_CONTEXT=jwst_1293.pmap  # targets.toml [defaults.SOSS] crds_context
        run "$HERE/soss_trace_rows.py" "$(newest "$PROD/exotedrf/firstpass" '*_centroids.csv')" "$OUT/tables/trace_rows.csv"
        trace="--trace-rows $OUT/tables/trace_rows.csv"
    fi
    mkdir -p "$STORE" "$R"
    ln -sfn "$STORE" "$R/uncal"
    for f in "$PROD"/uncal/*_uncal.fits; do
        REFS=$(taskset -c "$CPUS" "$PY" -E -s -c "
import sys
import crds
from jwst import datamodels
with datamodels.open(sys.argv[1]) as m:
    p = m.get_crds_parameters()
r = crds.getreferences(p, reftypes=['linearity', 'saturation', 'superbias'], observatory='jwst')
print(' '.join(f'{k}={v}' for k, v in sorted(r.items())))" "$f")
        get() { tr ' ' '\n' <<< "$REFS" | grep "^$1=" | cut -d= -f2; }
        SB=$(get superbias); case $SB in *.fits) sbarg="--superbias $SB" ;; *) sbarg= ;; esac
        say "$(basename "$f"): $REFS"
        run "$HERE/inject_uncal.py" "$f" "$R/uncal/$(basename "$f")" --depth-table "$OUT/tables/structured.csv" \
            --ld-table "$OUT/tables/ld_quad.csv" --specdata $specs --orbit "$PROD/orbit.json" --detector $dets \
            --period $period $sbarg --linearity "$(get linearity)" --saturation "$(get saturation)" --seed 2062 \
            --xd-window $xd $trace
    done
    mkdir -p "$OUT/injected_columns"
    mv "$R"/uncal/*_injected_columns.csv "$OUT/injected_columns/" ;;
stage123)
    if [ "$mode" = SOSS ]; then
        run "$D/soss_stage123.py" "${t}_inj" --exotedrf-python "$TEDRF_PY"
    else
        for det in $dets; do
            # Stages 1-2 take BATCH segments at a time, and each step's input is deleted once the next step has
            # run, to keep the home quota's floor: jwst and Eureka! reduce each file alone in these two stages.
            # The Stage 2 files are then gathered into the last Stage 2 run folder, the one Stage 3 reads.
            mkdir -p "$STORE/hold"
            mv "$R"/uncal/*_${det}_uncal.fits "$STORE/hold/"
            segs=("$STORE"/hold/*_${det}_uncal.fits)
            for ((i = 0; i < ${#segs[@]}; i += BATCH)); do
                mv "${segs[@]:i:BATCH}" "$STORE/"
                run "$D/reduce.py" "${t}_inj" "$det" stage 1; say "$det stage 1 done: segments $((i + 1)) on"
                rm -f "$R"/uncal/*_${det}_uncal.fits
                run "$D/reduce.py" "${t}_inj" "$det" stage 2; say "$det stage 2 done"
                rm -rf "$R/$det/Stage1"
            done
            last=$(ls -dt "$R/$det/Stage2"/S2_* | head -1)
            for run2 in "$R/$det/Stage2"/S2_*; do
                [ "$run2" = "$last" ] && continue
                mv "$run2"/*calints.fits "$last/"
                rm -rf "$run2"
            done
            say "$det: $(ls "$last"/*calints.fits | wc -l) Stage 2 files gathered in $last"
            run "$D/reduce.py" "${t}_inj" "$det" stage 3; say "$det stage 3 done"
            rm -rf "$R/$det/Stage2"
        done
    fi
    rm -f "$R"/uncal/*_uncal.fits ;;
s4white)
    for det in $dets; do run "$D/reduce.py" "${t}_inj" "$det" s4 sci; say "$det s4 done"; done
    run "$D/white_fit.py" "${t}_inj" ;;
s5)
    run "$D/reduce.py" "${t}_inj" s5 sci ;;
compare)
    bad=0
    for det in $dets; do
        for side in orig inj; do
            top=$PROD; [ $side = inj ] && top=$R
            run - "${t}" "$det" "$top" "$OUT/spectrum_${side}_$det.csv" <<'EOF'
import sys
from pathlib import Path

import compare
import pandas as pd
import reduce

t, det, top, out = sys.argv[1:5]
s = reduce.load_settings(t, det)
# The chain floor gates the depth and orbit only (todo.md): every channel is read here, and the channels under the
# floor are listed and kept in the table's chain_over_tau column.
floor, compare.MIN_CHAIN_OVER_TAU = compare.MIN_CHAIN_OVER_TAU, 0.0
f = compare.fitted_rp(Path(top), det, "sci", s["nwalkers"], s["nsteps"] - s["nburn"])
short = f[f["chain_over_tau"] < floor]
print(f"{top} {det}: {len(short)} channels under {floor:g} autocorrelation times: "
      + ", ".join(f"{c} ({r:.1f})" for c, r in zip(short["ch"], short["chain_over_tau"], strict=True)))
pd.DataFrame({"wave": 0.5 * (f["wave_low"] + f["wave_hig"]), "wave_low": f["wave_low"], "wave_hig": f["wave_hig"],
              "rp/rs": f["rp"], "rp/rs_err_low": f["err_lo"], "rp/rs_err_hih": f["err_hi"],
              "chain_over_tau": f["chain_over_tau"]}).to_csv(out)
EOF
        done
        # the visit's published-mask wavelengths, which the driver adds to the Stage 4 column mask (a driver
        # revision before that setting has no such key: nothing masked)
        masked=$(taskset -c "$CPUS" "$PY" -E -s -c "import json, sys, reduce
print(json.dumps(reduce.load_settings(sys.argv[1], sys.argv[2]).get('masked_wavelengths_um', [])))" "${t}_inj" "$det")
        say "$det: masked wavelengths $masked"
        cp "$PROD/orbit.json" "$OUT/orbit_orig.json"
        cp "$R/orbit.json" "$OUT/orbit_inj.json"
        rec=$(newest "$R/$det/Stage3" STAGE3_COMPLETE)
        taskset -c "$CPUS" "$PY" -E -s "$HERE/compare_injection.py" "$OUT/spectrum_orig_$det.csv" \
            "$OUT/spectrum_inj_$det.csv" "$OUT/tables/structured.csv" "$(newest "$(dirname "$rec")" 'S3_*_SpecData.h5')" \
            "$rec" "$OUT/compare_$det.csv" "$masked" > "$OUT/compare_$det.log" 2>&1 || bad=1
        band=$(awk 'NR == 1 {lo = $1} {hi = $2} END {print lo, hi}' "$R/$det/bins_sci.txt")
        run "$HERE/white_change.py" "$OUT/orbit_orig.json" "$OUT/orbit_inj.json" "$det" "$OUT/tables/structured.csv" \
            "$(newest "$(dirname "$rec")" 'S3_*_SpecData.h5')" "$rec" $band "$masked"
        grep -A3 "^$det: white-light" "$LOG" | tail -4 > "$OUT/white_$det.log"
    done
    say "compared; a G395 limit missed: $bad" ;;
*) echo "unknown phase $phase" >&2; exit 2 ;;
esac
say "phase $phase done"
date '+%F %T' > "$OUT/$phase.DONE"
