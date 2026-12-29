#!/usr/bin/env bash
set -euo pipefail
RECIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$RECIPE_DIR/recipe-environment.bash"
recipe_parse_arguments "$@"
if [[ "$THESEUS_RECIPE_STAGE" != all ]]; then
  echo 'This bounded test runs all stages together; use --stage all.' >&2
  exit 2
fi
cd "$THESEUS_TEST_OUTPUT"
# THESEUS_SHOW run
"$THESEUS_PYTHON" "$THESEUS_SOURCE/tests/flux_worker_device_integration_test.py" \
  --source "$THESEUS_SOURCE" --executable "$THESEUS_BUILD_AXISYMMETRIC/theseus" \
  --database "$THESEUS_DATABASE" --device "$THESEUS_DEVICE" \
  --ranks "$THESEUS_RANKS" --results "$THESEUS_TEST_OUTPUT"
# THESEUS_SHOW_END
