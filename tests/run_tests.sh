#!/usr/bin/env bash
# tests/run_tests.sh -- Parallelized Zero-Python Scientific Wombat & Physics Suite
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

WOMBAT_DIR="${WOMBAT_DIR:-$ROOT/../wombat}"
WOMBAT_DIR="$(cd "$WOMBAT_DIR" && pwd)"
BIN="${WOMBAT_BIN:-$WOMBAT_DIR/build/wombat_c}"
CORE_WLIB="$WOMBAT_DIR/wlib"
CORE_RT="$WOMBAT_DIR/runtime"
SCIW_WLIB="$ROOT/wlib"

if [ ! -x "$BIN" ]; then
  echo "ERROR: Wombat4 compiler not found at $BIN (run 'make bootstrap' in $WOMBAT_DIR first)" >&2
  exit 1
fi

TMPD="$(mktemp -d)"
trap 'rm -rf "$TMPD"' EXIT

PASS=0
FAIL=0

ok() { PASS=$((PASS + 1)); printf "  [PASS] %s\n" "$1"; }
fail() { FAIL=$((FAIL + 1)); printf "  [FAIL] %s: %s\n" "$1" "$2" >&2; }

assert_contains() {
  local label="$1" haystack="$2" needle="$3"
  if printf "%s" "$haystack" | grep -qF -- "$needle"; then
    ok "$label"
  else
    fail "$label" "expected substring: $needle"
  fi
}

echo "=== 1. Scientific Wombat Static Check & Native GA/Tensor/Units Binary ==="
if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_ga_tensor_units.w 2>&1)"; then
  assert_contains "check examples/sciw_ga_tensor_units.w" "$out" "check OK"
else
  fail "check examples/sciw_ga_tensor_units.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_ga_tensor_units.w "$TMPD/sciw_demo" 2>&1)"; then
  sciw_out="$("$TMPD/sciw_demo" 2>&1)"
  assert_contains "sciw_ga_tensor_units.w native binary outputs 6" "$sciw_out" "6"
else
  fail "build sciw_ga_tensor_units.w" "$out"
fi

if [ "${WOMBAT_TEST_QUICK:-0}" = "1" ]; then
  echo "=== 2. Literate Physics PDFs (skipped via WOMBAT_TEST_QUICK=1) ==="
else
  echo "=== 2. Live-Verified Literate Physics PDFs (running 6 papers in parallel) ==="
  PAPERS=(
    examples/clifford11_1_witt_demo.w
    examples/clifford11_1_geometry.w
    examples/clifford11_1_strings.w
    examples/lasenby_sta_octonions.w
    examples/baez_e7_three_generations.w
    examples/unified_sta_e7_clifford11_1.w
  )
  PIDS=()
  for idx in "${!PAPERS[@]}"; do
    p="${PAPERS[$idx]}"
    base="$(basename "$p" .w)"
    if [ "${WOMBAT_WRITE_PDFS:-0}" = "1" ]; then
      out_pdf="$ROOT/examples/${base}.pdf"
    else
      out_pdf="$TMPD/${base}.pdf"
    fi
    (
      if "$BIN" -I "$SCIW_WLIB" literate "$CORE_WLIB" "$CORE_RT" "$p" "$out_pdf" > "$TMPD/lit_${idx}.out" 2>&1; then
        echo 0 > "$TMPD/lit_${idx}.rc"
      else
        echo 1 > "$TMPD/lit_${idx}.rc"
      fi
    ) &
    PIDS+=("$!")
  done
  for pid in "${PIDS[@]}"; do
    wait "$pid" || true
  done
  for idx in "${!PAPERS[@]}"; do
    p="${PAPERS[$idx]}"
    base="$(basename "$p" .w)"
    if [ "${WOMBAT_WRITE_PDFS:-0}" = "1" ]; then
      out_pdf="$ROOT/examples/${base}.pdf"
    else
      out_pdf="$TMPD/${base}.pdf"
    fi
    rc="$(cat "$TMPD/lit_${idx}.rc" 2>/dev/null || echo 1)"
    out="$(cat "$TMPD/lit_${idx}.out" 2>/dev/null || echo "")"
    if [ "$rc" = "0" ] && [ -s "$out_pdf" ]; then
      ok "literate PDF + live @verify: $p"
    else
      fail "literate $p" "$out"
    fi
  done
fi

echo ""
echo "========================================"
echo "wombat-sciw Test Summary: $PASS passed, $FAIL failed (ZERO Python)"
echo "========================================"
[ "$FAIL" -eq 0 ]
