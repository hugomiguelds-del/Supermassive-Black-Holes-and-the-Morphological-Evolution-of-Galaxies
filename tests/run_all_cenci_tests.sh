#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TMP="${TMPDIR:-/tmp}"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_bh_spin.cpp" -o "$TMP/abeg_spin_tests"
"$TMP/abeg_spin_tests"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_cenci_adapter.cpp" -o "$TMP/abeg_cenci_adapter_tests"
"$TMP/abeg_cenci_adapter_tests"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_cenci_regime.cpp" -o "$TMP/abeg_cenci_regime_tests"
"$TMP/abeg_cenci_regime_tests"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_cenci_semianalytic.cpp" -o "$TMP/abeg_cenci_semianalytic_tests"
"$TMP/abeg_cenci_semianalytic_tests"
python3 "$ROOT/tests/validate.py"
