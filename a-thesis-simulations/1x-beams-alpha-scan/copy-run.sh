#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec python3 "$scan_dir/../common-header/prepare-beam-scan.py" alpha "$scan_dir" stellar-ai \
  "0.1e-3 0.3e-3 0.5e-3 2.5e-3" "$@"
