#!/usr/bin/env bash
set -eu
export INTERACTIVE_CASE_DIR
INTERACTIVE_CASE_DIR=$(cd -- "$(dirname -- "$0")" && pwd -P)
export INTERACTIVE_FINAL_FRAME=75
exec bash "$INTERACTIVE_CASE_DIR/../../a-thesis-simulations/common-header/run-interactive-until-complete.sh" "$@"
