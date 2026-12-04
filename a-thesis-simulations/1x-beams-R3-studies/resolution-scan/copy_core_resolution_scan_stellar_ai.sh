#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec python3 "$scan_dir/../../common-header/prepare-beam-scan.py" resolution "$scan_dir" stellar-ai \
  "vpar/32 vpar/48 vpar/56" "$@"
