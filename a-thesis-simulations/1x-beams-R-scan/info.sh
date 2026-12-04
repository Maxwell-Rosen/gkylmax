#!/usr/bin/env bash
set -euo pipefail
scan=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
exec bash "$scan/../common-header/mirror-scan-info.sh" "$scan" "$@"
