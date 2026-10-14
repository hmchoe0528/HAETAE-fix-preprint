#!/bin/bash
# The reference and the AVX2 implementation, both built natively on this
# x86_64 CPU, must produce the same hyperball samples (tools/tests/hyperball_test.c).
# usage: tools/tests/equal_ref_avx2.sh [seeds=1000]
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
N=${1:-1000}
grep -qw avx2 /proc/cpuinfo 2>/dev/null || { echo "skipped: no AVX2 support on this CPU"; exit 77; }
T=$(mktemp -d)
status=0
cd "$ROOT"
for m in 2 3 5; do
  ${CC:-gcc} -O3 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -Iref/include ref/src/*.c tools/tests/hyperball_test.c -o "$T/hr" &&
    ${CC:-gcc} -O3 -mavx2 -maes -march=native -w -DHAETAE_MODE=$m -Iavx2/include avx2/src/*.c avx2/src/*.S \
      tools/tests/hyperball_test.c -o "$T/ha" || { echo "mode$m: build failed"; status=1; continue; }
  "$T/hr" "$N" >"$T/r.txt"; "$T/ha" "$N" >"$T/a.txt"
  if cmp -s "$T/r.txt" "$T/a.txt"; then echo "mode$m: hyperball samples ref == avx2 ($N seeds)"
  else echo "mode$m: hyperball samples DIFFER"; status=1; fi
done
rm -rf "$T"
exit $status
