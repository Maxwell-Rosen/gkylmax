#!/usr/bin/env bash
# Called by the local beams and Maxwellian R-scan copy-run scripts.
set -euo pipefail
scan=$1
shift
root=$(cd -- "$scan/.." && pwd -P)
family=$(basename -- "$scan" -R-scan)
mode=prepare
machine=perlmutter
dry_run=false
calibration_args=()
ratios=()

usage() {
  cat <<'EOF'
Usage: copy-run.sh [--prepare|--optimize|--build|--submit] [--machine perlmutter|stellar-ai]
                   [--gpu] [--ranks N] [--dry-run] [R ...]
Prepare the selected ratios (default 3 5 10 15 22 50), preserving existing
calibrated wrappers. --optimize calibrates against R32 and builds the case.
--submit calibrates, builds and submits each case. --gpu uses an allocated
GPU for calibration; its default is a serial CPU launch. Set PSI_DIR to use
equilibria outside the repository's generate_efit directory.
EOF
}

while (($#)); do
  case "$1" in
    --prepare|--optimize|--build|--submit) mode=${1#--};;
    --machine) machine=${2:?missing cluster name}; shift;;
    --gpu) calibration_args+=(--gpu);;
    --ranks) calibration_args+=(--ranks "${2:?missing rank count}"); shift;;
    --dry-run) dry_run=true;;
    -h|--help) usage; exit;;
    3|5|10|15|22|50) ratios+=("$1");;
    *) echo "Unknown option or mirror ratio: $1" >&2; exit 2;;
  esac
  shift
done
case "$machine" in perlmutter|stellar-ai) ;; *) echo "Unknown cluster: $machine" >&2; exit 2;; esac
if (( ${#ratios[@]} == 0 )); then ratios=(3 5 10 15 22 50); fi
if [[ $mode != prepare && $dry_run == false ]]; then source "$root/common-header/cluster-env.sh" "$machine"; fi
case "$family" in
  1x-beams) tag=bem; scale=ENERGY_EV; defaults="$root/common-header/beam_defaults.h";;
  1x-maxw) tag=max; scale=TEMPERATURE_EV; defaults="$root/1x-maxw/sim.c";;
  *) echo "Unknown scan family: $family" >&2; exit 2;;
esac
# A newly created case starts from R32. Existing calibrated wrappers supply
# their own initial coefficients on subsequent optimizations.
amp=$(awk '$2=="GK_POA_BEAM_SOURCE_AMPLITUDE" && $1=="#define" {print $3; exit}' "$defaults")
temp=$(awk -v key="GK_POA_BEAM_$scale" '$2==key && $1=="#define" {print $3; exit}' "$defaults")
[[ -n $amp && -n $temp ]]
for ratio in "${ratios[@]}"; do
  case_dir="$scan/R-scan/R-$ratio"
  echo "$mode $case_dir ($machine)"
  if [[ -f "$case_dir/sim.c" ]]; then
    grep -qx "#define GK_POA_MIRROR_RATIO $ratio" "$case_dir/sim.c" || {
      echo "Unexpected mirror ratio in $case_dir/sim.c" >&2; exit 1;
    }
  fi
  if $dry_run; then continue; fi
  mkdir -p "$case_dir"
  if [[ ! -f "$case_dir/sim.c" ]]; then
    cat > "$case_dir/sim.c" <<EOF
#define GK_POA_MIRROR_RATIO $ratio
#define GK_POA_BEAM_SOURCE_AMPLITUDE $amp
#define GK_POA_BEAM_$scale $temp
#include "../../core/sim.c"
EOF
  fi
  python3 "$root/common-header/prepare-launch.py" "$scan/core" "$case_dir" "poa-$tag-R-$ratio"
  for name in optimize_source_params.py optimize_source_params.sh; do
    if [[ ! -e "$case_dir/$name" ]]; then ln -s "../../core/$name" "$case_dir/$name"; fi
  done
  if [[ ! -e "$case_dir/submit-restarts.sh" ]]; then
    ln -s ../../../common-header/submit-restarts.sh "$case_dir/submit-restarts.sh"
  fi
  if [[ $mode == prepare ]]; then continue; fi
  if [[ $mode == submit && -s "$case_dir/zzim-ion_75.gkyl" && -s "$case_dir/zzim-field_75.gkyl" ]]; then
    echo "Skipping completed case $case_dir"
    continue
  fi
  if [[ $mode == optimize || $mode == submit ]]; then
    if compgen -G "$case_dir/zzim-ion_[0-9]*.gkyl" >/dev/null; then
      if [[ $mode == optimize ]]; then
        echo "Calibration would change a case with existing checkpoints: $case_dir" >&2; exit 1
      fi
      echo "Keeping source coefficients for restart in $case_dir"
    else
      (cd "$case_dir" && bash optimize_source_params.sh "${calibration_args[@]}")
    fi
  fi
  make -C "$case_dir" sim
  if [[ $mode == submit ]]; then (cd "$case_dir" && sbatch "jobscript-gkyl-$machine"); fi
done
