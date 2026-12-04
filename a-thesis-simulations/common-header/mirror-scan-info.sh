#!/usr/bin/env bash
# Read the quantities used in the original mirror-ratio confinement plot.
set -euo pipefail
scan=$1
family=$(basename -- "$scan" -R-scan)
prefix=
variables=(intM0dx intM0Sdx nu_ii)
if [[ $family == 1x-beams ]]; then prefix=beams_; variables+=(ion_M0mid); fi

integrated_file() {
  local stem=$1
  if [[ -f ${stem}_HamiltonianMoments.gkyl ]]; then
    echo "${stem}_HamiltonianMoments.gkyl"
  else
    echo "${stem}_moms.gkyl"
  fi
}

for variable in "${variables[@]}"; do
  for ratio in 3 5 10 15 22 32 50; do
    case_dir="$scan/R-scan/R-$ratio"
    if (( ratio == 32 )); then case_dir="$scan/../$family"; fi
    case "$variable" in
      intM0dx) args=("$(integrated_file "$case_dir/zzim-ion_integrated")" sel --z0 -1 -c 0);;
      intM0Sdx) args=("$(integrated_file "$case_dir/zzim-ion_source_integrated")" sel --z0 -1 -c 0);;
      nu_ii) args=("$case_dir/zzim-ion_lbo_nu_sum_75.gkyl" interp sel --z0 0.0);;
      ion_M0mid) args=("$case_dir/zzim-ion_M0_75.gkyl" interp sel --z0 0.0);;
    esac
    value=$(pgkyl "${args[@]}" info | awk '/Maximum:/ {print $3; found=1} END {if (!found) exit 1}')
    printf '%s%s_R%s = %s\n' "$prefix" "$variable" "$ratio" "$value"
  done
done
