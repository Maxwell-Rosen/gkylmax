#!/usr/bin/env bash
# Cancel this user's jobs submitted from this beam mirror-ratio scan.
set -euo pipefail
scan=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
case "${1:-}" in
  "") dry_run=false;;
  --dry-run) dry_run=true;;
  *) echo "Usage: $0 [--dry-run]" >&2; exit 2;;
esac
jobs=$(squeue --noheader --user "$(id -un)" --format='%i|%Z')
while IFS='|' read -r job directory; do
  [[ -n $job && -d $directory ]] || continue
  directory=$(cd -- "$directory" && pwd -P)
  case "$directory" in
    "$scan"/R-scan/R-3|"$scan"/R-scan/R-5|"$scan"/R-scan/R-10|"$scan"/R-scan/R-15|"$scan"/R-scan/R-22|"$scan"/R-scan/R-50)
      echo "Cancel $job in $directory"
      if ! $dry_run; then scancel "$job"; fi
      ;;
  esac
done <<< "$jobs"
