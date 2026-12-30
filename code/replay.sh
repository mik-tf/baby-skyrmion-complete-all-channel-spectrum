#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CODE="$ROOT/code"
RES="$ROOT/results"
mkdir -p "$RES"

CFLAGS_BASE="-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno -fno-trapping-math"

count_matches() {
  local pat="$1"
  local input="$2"
  local out=""
  local rc=0
  out=$(printf '%s\n' "$input" | grep -cE "$pat") && rc=0 || rc=$?
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 1 ]; then
    echo "ERROR: grep -cE failed with status $rc for pattern: $pat" >&2
    return 1
  fi
  printf '%s' "$out"
}

echo "=== 1. Compiler version ==="
gcc --version | head -n 1

echo "=== 2. Building C99 zero-libm certifier (-O2, -O0, UBSan+ASan) ==="
gcc $CFLAGS_BASE -O2 "$CODE/cert_baby_skyrmion.c" -o "$CODE/cert_O2"
gcc $CFLAGS_BASE -O0 "$CODE/cert_baby_skyrmion.c" -o "$CODE/cert_O0"
gcc $CFLAGS_BASE -O1 -fsanitize=undefined,address -fno-sanitize-recover=all "$CODE/cert_baby_skyrmion.c" -o "$CODE/cert_ub"

echo "=== 3. Binary instruction & symbol audit (0 FMA / 0 hwsqrt / 0 x87 / 0 libm) ==="
for b in "$CODE/cert_O0" "$CODE/cert_O2" "$CODE/cert_ub"; do
  mnem=$(objdump -d "$b" | awk -F '\t' 'NF >= 3 { split($3, a, /[[:space:]]+/); print a[1] }')
  elf=$(readelf -d "$b")
  FMA_CNT=$(count_matches '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' "$mnem")
  SQRT_CNT=$(count_matches '^v?sqrt(sd|ss|pd|ps)' "$mnem")
  X87_CNT=$(count_matches '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' "$mnem")
  LIBM_CNT=$(count_matches 'libm' "$elf")
  echo "Audit $b: FMA=$FMA_CNT hwsqrt=$SQRT_CNT x87=$X87_CNT libm=$LIBM_CNT"
  test "$FMA_CNT" -eq 0
  test "$SQRT_CNT" -eq 0
  test "$X87_CNT" -eq 0
  test "$LIBM_CNT" -eq 0
done

echo "=== 4. Byte-identical replay across -O2, -O0, and UBSan+ASan ==="
"$CODE/cert_O2" --cert > "$RES/cert_O2.txt"
"$CODE/cert_O0" --cert > "$RES/cert_O0.txt"
"$CODE/cert_ub" --cert > "$RES/cert_ub.txt"
cmp "$RES/cert_O2.txt" "$RES/cert_O0.txt"
cmp "$RES/cert_O2.txt" "$RES/cert_ub.txt"
"$CODE/cert_O2" --sabotage > "$RES/sabotage_O2.txt"
"$CODE/cert_O0" --sabotage > "$RES/sabotage_O0.txt"
"$CODE/cert_ub" --sabotage > "$RES/sabotage_ub.txt"
cmp "$RES/sabotage_O2.txt" "$RES/sabotage_O0.txt"
cmp "$RES/sabotage_O2.txt" "$RES/sabotage_ub.txt"
sha256sum "$RES/cert_O2.txt" "$RES/sabotage_O2.txt"
echo "BYTE_IDENTICAL_PASS (-O2 == -O0 == UBSan+ASan)"

echo "=== 5. Outward-decimal & sabotage checks ==="
python3 "$CODE/check_sabotage.py"
python3 "$CODE/check_outward_decimals.py" --self-test

echo "REPLAY_COMPLETE"
