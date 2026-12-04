#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec python3 "$scan_dir/../common-header/prepare-beam-scan.py" resolution "$scan_dir" stellar-ai \
  "z/128 z/192 z/256 z/320" "$@"
