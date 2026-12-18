#!/bin/bash
# Stage 1 of the WASP-166b NRS1 part-segment (ints 5041-5160) under three cuts and five Stage 1 configurations.
# usage: run_s1.sh CPU CUT CONFIG [CUT CONFIG ...]
set -u
B=${WORK:?set WORK to the work folder; runs/ go inside it}
ORIG=${S1_ECF:?set S1_ECF to the Stage 1 control file of the raw-injection proof, S1_proof_nrs1.ecf}
PY=${PY:?set PY to the Eureka! Python}
: "${CRDS_PATH:?set CRDS_PATH to the CRDS cache}"
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu CRDS_CONTEXT=jwst_1535.pmap
: "${TMPDIR:?set TMPDIR}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
cpu=$1; shift
while [ $# -ge 2 ]; do
    cut=$1; cfg=$2; shift 2
    run=$B/runs/s1_${cut}_$cfg
    [ -e "$run/DONE" ] && continue
    mkdir -p "$run/ecf"
    ecf=$run/ecf/S1_proof_nrs1.ecf
    sed -e "s|^topdir .*|topdir   $B/runs/|" -e "s|^inputdir .*|inputdir   uncal_$cut/|" \
        -e "s|^outputdir .*|outputdir   s1_${cut}_$cfg/out/|" "$ORIG" > "$ecf"
    case $cfg in *tp*) echo "minimum_sigclip_groups    100000" >> "$ecf";; esac
    case $cfg in *nobias*) sed -i -e "s|^bias_correction .*|bias_correction   None|" "$ecf";; esac
    case $cfg in *noglbs*) sed -i -e "s|^grouplevel_bg .*|grouplevel_bg   False|" "$ecf";; esac
    (cd "$run" && timeout 30m taskset -c "$cpu" "$PY" -E -s -c "from eureka.S1_detector_processing.s1_process import rampfitJWST; rampfitJWST('proof_nrs1', ecf_path='$run/ecf/')" > "$run/s1.log" 2>&1) \
        && date > "$run/DONE" || date > "$run/FAILED"
done
