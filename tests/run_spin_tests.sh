#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${TMPDIR:-/tmp}/abeg_test_bh_spin"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_bh_spin.cpp" -o "$OUT"
"$OUT"
