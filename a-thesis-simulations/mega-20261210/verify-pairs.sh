#!/bin/bash -l
#SBATCH -J thesis-pair-check
#SBATCH -A m4487
#SBATCH -q debug
#SBATCH -C gpu
#SBATCH -N 4
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH -t 00:05:00
#SBATCH -o verify-%j.out
set -eo pipefail
base=$SLURM_SUBMIT_DIR
source "$base/../common-header/cluster-env.sh" perlmutter
mapfile -t nodes < <(scontrol show hostnames "$SLURM_JOB_NODELIST")
check() (
  cd "$base"
  mkdir -p "verify-$SLURM_JOB_ID/pair-$1"
  cd "verify-$SLURM_JOB_ID/pair-$1"
  export NCCL_DEBUG=WARN
  bash "$base/launch-pair.sh" "${nodes[$1]},${nodes[$1+1]}" "$base/../$2/sim" -g -M -c 8 -s 2 > run.out 2>&1
  grep -F 'Step 1 at t =' run.out
  test -s zzim-ion_0.gkyl
)
check 0 1x-beams-R-scan/R-scan/R-3 & first=$!
check 2 1x-beams-R3-studies/resolution-scan/z-scan/192 & second=$!
rc=0
wait "$first" || rc=1
wait "$second" || rc=1
exit "$rc"
