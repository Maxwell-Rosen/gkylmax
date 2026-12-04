#!/usr/bin/env bash
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/cluster-env.sh" "$1"
num_gpu=${SLURM_GPUS:-${SLURM_NTASKS:?Expected a Slurm GPU allocation}}
cut_axis=${2:?Expected the simulation decomposition axis}
restart_frame=-1
for file in zzim-ion_[0-9]*.gkyl; do
  [[ $file =~ ^zzim-ion_([0-9]+)\.gkyl$ ]] || continue
  frame=$((10#${BASH_REMATCH[1]}))
  if (( frame > restart_frame )); then
    restart_frame=$frame
  fi
done

cmd=(./sim -g)
if (( num_gpu > 1 )); then
  cmd=(srun -u -n "$num_gpu" --gpus "$num_gpu" "${cmd[@]}" -M "$cut_axis" "$num_gpu")
fi

if (( restart_frame >= 0 )); then
  echo "Resuming from file $restart_frame"
  cmd+=(-r "$restart_frame")
else
  echo "No matching files found. Starting from the beginning"
fi

echo "${cmd[*]}"
exec "${cmd[@]}"
