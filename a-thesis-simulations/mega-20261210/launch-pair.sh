#!/bin/bash
set -eu
hosts=$1
shift
# Gkeyll selects the CUDA device by rank. Each local rank needs all four ordinals.
exec srun --exclusive --exact --kill-on-bad-exit=1 -u -N2 -n8 --ntasks-per-node=4 -w "$hosts" --gpus-per-node=4 --gpu-bind=none "$@"
