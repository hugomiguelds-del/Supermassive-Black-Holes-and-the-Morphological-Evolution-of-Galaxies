#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${TMPDIR:-/tmp}/abeg_test_cenci_adapter"
g++ -std=c++17 -O2 -Wall -Wextra -pedantic "$ROOT/tests/test_cenci_adapter.cpp" -o "$OUT"
"$OUT"
