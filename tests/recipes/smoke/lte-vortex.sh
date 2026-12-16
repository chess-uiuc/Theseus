#!/usr/bin/env bash
set -euo pipefail

RECIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$RECIPE_DIR/recipe-environment.bash"
recipe_parse_arguments "$@"
LTE_CONFIG="$THESEUS_TEST_OUTPUT/LTEVortex/config.json"
recipe_config_with_database "$THESEUS_SOURCE/TestCases/LTE/Euler/LTEVortex/config.json" "$LTE_CONFIG"

RUN_OUTPUT="$THESEUS_TEST_OUTPUT/run"
RUN_OUTPUT_REL="$(recipe_output_relative_to_source "$RUN_OUTPUT")"

echo "==> Run the LTE Vortex smoke test"
(
  cd "$THESEUS_SOURCE"
  # THESEUS_SHOW run
  scripts/run_theseus.sh \
    -b "$THESEUS_BUILD_STANDARD" \
    -p "$THESEUS_RANKS" \
    -r "$THESEUS_DEVICE" \
    -c "$LTE_CONFIG" \
    -m "$THESEUS_SOURCE/TestCases/LTE/Euler/LTEVortex/LTEVortex.mesh" \
    -t 1e-5 \
    -n 100 \
    -o "$RUN_OUTPUT_REL"
  # THESEUS_SHOW_END
)
