#!/usr/bin/env bash
set -euo pipefail
RECIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$RECIPE_DIR/recipe-environment.bash"
recipe_parse_arguments "$@"
CASES="$THESEUS_TEST_OUTPUT/cases"
if [[ "$THESEUS_RECIPE_STAGE" == all || "$THESEUS_RECIPE_STAGE" == prepare ]]; then
  # THESEUS_SHOW prepare
  "$THESEUS_PYTHON" "$THESEUS_SOURCE/tests/axisymmetric_mms_test.py" prepare --source "$THESEUS_SOURCE" --results "$CASES"
  # THESEUS_SHOW_END
fi
if [[ "$THESEUS_RECIPE_STAGE" == all || "$THESEUS_RECIPE_STAGE" == run ]]; then
  # THESEUS_SHOW run
  for CASE in cns-axis-p2-n4 cns-axis-p2-n8 cns-axis-p2-n16 cns-axis-p2-n32 cns-axis-p3-n4 cns-axis-p3-n8 cns-axis-p3-n16 cns-axis-p3-n32 cns-axis-p3-n32-halfdt; do
    "$THESEUS_SOURCE/scripts/run_theseus.sh" -e "$THESEUS_BUILD_AXISYMMETRIC/theseus" \
      -c "$CASES/$CASE/config.json" -o "$CASES/$CASE/launch" \
      -p "$THESEUS_RANKS" -r "$THESEUS_DEVICE" -P -k > "$CASES/$CASE/run.log" 2>&1
  done
  # THESEUS_SHOW_END
fi
if [[ "$THESEUS_RECIPE_STAGE" == all || "$THESEUS_RECIPE_STAGE" == compare ]]; then
  # THESEUS_SHOW compare
  "$THESEUS_PYTHON" "$THESEUS_SOURCE/tests/axisymmetric_mms_test.py" check --source "$THESEUS_SOURCE" --results "$CASES"
  # THESEUS_SHOW_END
fi
