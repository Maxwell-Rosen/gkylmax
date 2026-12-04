#!/usr/bin/env bash
# Run in a case directory. Usage: submit-restarts.sh [stellar-ai|perlmutter] [count]
set -euo pipefail
# The case entry points are symlinks to this file.
entry_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ -f $entry_dir/sim.c ]]; then cd "$entry_dir"; fi
machine=${1:-stellar-ai}
count=${2:-5}
if [[ ! $machine =~ ^(stellar-ai|perlmutter)$ || ! $count =~ ^[1-9][0-9]*$ || $# -gt 2 ]]; then
  echo "Usage: $0 [stellar-ai|perlmutter] [positive job count]" >&2
  exit 2
fi
[[ -x ./sim ]] || { echo "Build sim in $PWD before submitting." >&2; exit 1; }
dependency=()
for ((i=0; i<count; ++i)); do
  result=$(sbatch --parsable "${dependency[@]}" "jobscript-gkyl-$machine")
  id=${result%%;*}
  [[ $id =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch result: $result" >&2; exit 1; }
  echo "Submitted job $id"
  dependency=(--dependency="afterany:$id")
done
