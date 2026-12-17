#!/bin/bash
# usage: dispatch.sh <queue_file> <jobs_json> <out_dir> <obs_npz> <work_dir> <prefix>
# For each core of 39-43 with no active mfisher unit, start the next queue line ("tag ids" or "tag rt <ref>").
# Launched lines move to <queue_file>.done with their core.
set -u
Q=$1; J=$2; O=$3; OBS=$4; W=$5; P=$6
M=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/mass_fisher
touch $Q.done
for c in 39 40 41 42 43; do
  busy=0
  for u in $(systemctl --user list-units --state=active --plain --no-legend 'mfisher-*' | awk '{print $1}'); do
    a=$(systemctl --user show -p ExecStart --value $u | grep -o "drive[a-z_]*.sh [0-9]*" | awk '{print $2}')
    [ "$a" = "$c" ] && busy=1
  done
  [ $busy = 1 ] && continue
  line=$(head -n1 $Q); [ -z "$line" ] && break
  sed -i 1d $Q
  read tag ids ref <<< "$line"
  if [ "$ids" = rt ]; then
    systemd-run --user --collect --unit=mfisher-$P-$tag --working-directory=$M -E TMPDIR=/home/imalsky/tmp \
      -p StandardOutput=append:$M/logs/$P-$tag.log -p StandardError=append:$M/logs/$P-$tag.log \
      /bin/bash $M/drive_rt.sh $c $W $J $ref $O
  else
    bash $M/launch.sh $P-$tag $c $ids $J $O $OBS $W
  fi
  echo "$line cpu $c $(date +%s)" >> $Q.done
done
