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
  if sciw_out="$("$TMPD/sciw_demo" 2>&1)"; then
    assert_contains "sciw_ga_tensor_units.w native binary outputs 6" "$sciw_out" "6"
  else
    fail "run sciw_ga_tensor_units.w" "$sciw_out"
  fi
else
  fail "build sciw_ga_tensor_units.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase01_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase01_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase01_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase01_verify.w "$TMPD/sciw_phase01" 2>&1)"; then
  if p01_out="$("$TMPD/sciw_phase01" 2>&1)"; then
    assert_contains "sciw_phase01_verify.w passes all 15 Phase 0+1 suites" "$p01_out" "PHASE_0_1_ALL_15_SUITES_PASSED"
  else
    fail "run sciw_phase01_verify.w" "$p01_out"
  fi
else
  fail "build sciw_phase01_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase2_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase2_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase2_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase2_verify.w "$TMPD/sciw_phase2" 2>&1)"; then
  if p2_out="$("$TMPD/sciw_phase2" 2>&1)"; then
    assert_contains "sciw_phase2_verify.w passes all 7 Phase 2 pillars" "$p2_out" "PHASE_2_ALL_7_PILLARS_PASSED"
  else
    fail "run sciw_phase2_verify.w" "$p2_out"
  fi
else
  fail "build sciw_phase2_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase3_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase3_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase3_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase3_verify.w "$TMPD/sciw_phase3" 2>&1)"; then
  if p3_out="$("$TMPD/sciw_phase3" 2>&1)"; then
    assert_contains "sciw_phase3_verify.w passes all 6 Phase 3 pillars" "$p3_out" "PHASE_3_ALL_6_PILLARS_PASSED"
  else
    fail "run sciw_phase3_verify.w" "$p3_out"
  fi
else
  fail "build sciw_phase3_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase4_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase4_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase4_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase4_verify.w "$TMPD/sciw_phase4" 2>&1)"; then
  if p4_out="$("$TMPD/sciw_phase4" 2>&1)"; then
    assert_contains "sciw_phase4_verify.w passes all 7 Phase 4 pillars" "$p4_out" "PHASE_4_ALL_7_PILLARS_PASSED"
  else
    fail "run sciw_phase4_verify.w" "$p4_out"
  fi
else
  fail "build sciw_phase4_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase5_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase5_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase5_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase5_verify.w "$TMPD/sciw_phase5" 2>&1)"; then
  if p5_out="$("$TMPD/sciw_phase5" 2>&1)"; then
    assert_contains "sciw_phase5_verify.w passes all 7 Phase 5 pillars" "$p5_out" "PHASE_5_ALL_7_PILLARS_PASSED"
  else
    fail "run sciw_phase5_verify.w" "$p5_out"
  fi
else
  fail "build sciw_phase5_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" check "$CORE_WLIB" examples/sciw_phase6_verify.w 2>&1)"; then
  assert_contains "check examples/sciw_phase6_verify.w" "$out" "check OK"
else
  fail "check examples/sciw_phase6_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" build-c "$CORE_WLIB" "$CORE_RT" examples/sciw_phase6_verify.w "$TMPD/sciw_phase6" 2>&1)"; then
  if p6_out="$("$TMPD/sciw_phase6" 2>&1)"; then
    assert_contains "sciw_phase6_verify.w passes all 7 Phase 6 pillars" "$p6_out" "PHASE_6_ALL_7_PILLARS_PASSED"
  else
    fail "run sciw_phase6_verify.w" "$p6_out"
  fi
else
  fail "build sciw_phase6_verify.w" "$out"
fi

if out="$("$BIN" -I "$SCIW_WLIB" verify-laws "$CORE_WLIB" tests/laws 2>&1)"; then
  assert_contains "verify-laws tests/laws (0 holes + Mini-TLC)" "$out" "[laws] OK"
else
  fail "verify-laws tests/laws" "$out"
fi

if [ "${WOMBAT_TEST_QUICK:-0}" = "1" ]; then
  echo "=== 2. Literate Physics PDFs (skipped via WOMBAT_TEST_QUICK=1) ==="
else
  MAX_JOBS="${WOMBAT_JOBS:-2}"
  echo "=== 2. Live-Verified Literate Physics PDFs (13 papers, max $MAX_JOBS concurrent) ==="
  PAPERS=(
    examples/clifford11_1_witt_demo.w
    examples/clifford11_1_geometry.w
    examples/clifford11_1_strings.w
    examples/lasenby_sta_octonions.w
    examples/baez_e7_three_generations.w
    examples/unified_sta_e7_clifford11_1.w
    examples/cartan_schwarzschild_gr.w
    examples/dec_maxwell_navier_stokes.w
    examples/reed_dga_plots.w
    examples/spectral_optim_hmc.w
    examples/ncg_spectral_shapes.w
    examples/prolate_weil_zeta.w
    examples/connes_hamilton_baez_lasenby.w
  )
  PIDS=()
  for idx in "${!PAPERS[@]}"; do
    p="${PAPERS[$idx]}"
    # Run the heavy 17-figure reed_dga_plots.w solo to avoid peak RSS overlap with gcc -O2
    if [ "$p" = "examples/reed_dga_plots.w" ]; then
      for pid in "${PIDS[@]}"; do wait "$pid" || true; done
      PIDS=()
    else
      # Bounded worker pool so concurrent gcc -O2 builds never OOM the host
      while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do
        sleep 0.5
      done
    fi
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
    if [ "$p" = "examples/reed_dga_plots.w" ]; then
      for pid in "${PIDS[@]}"; do wait "$pid" || true; done
      PIDS=()
    fi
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
