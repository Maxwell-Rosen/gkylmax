#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec python3 "$scan_dir/../common-header/prepare-beam-scan.py" resolution "$scan_dir" perlmutter \
  "z/64 z/96 z/128 z/192 z/320 z/400 vpar/32 vpar/48 vpar/56 mu/8 mu/16 mu/24" "$@"
