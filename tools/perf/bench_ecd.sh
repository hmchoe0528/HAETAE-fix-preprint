#!/bin/bash
# Measures n_hyper, the empirical per-iteration norm factor 2(B/B')^d, and the
# encoding acceptance p_ecd of the current reference implementation in one
# self-consistent run per parameter set, with the per-key spread for the
# key-independence check (tools/perf/ecd_count.c).
# usage: tools/perf/bench_ecd.sh
# Environment: CC (default gcc), CORE, OUT (result file), KEYS and SIGS
# (default 1000 each), MODES (default "2 3 5").
# Run on the measurement machine of App. D.2 (i7-1265U, performance governor,
# Turbo/HT off); the counts themselves are machine-independent, only reproducible.
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
CC=${CC:-gcc}
. "$ROOT/tools/perf/common.sh"
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/ecd-$(date +%Y%m%d-%H%M%S).txt}
N="-DKEYS=${KEYS:-1000} -DSIGS=${SIGS:-1000}"
PIN=""
[ -n "$CORE" ] && command -v taskset >/dev/null && PIN="taskset -c $CORE"
{
  echo "# $(date)"
  if [ -r /proc/cpuinfo ]; then echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"; fi
  echo "# kernel: $(uname -srm); compiler: $($CC --version | head -1); core ${CORE:-none}"
  echo "# current reference implementation; KEYS=${KEYS:-1000} SIGS=${SIGS:-1000}"
} | tee "$OUT"
others() { ls "$1"/src/*.c "$1"/src/*.S 2>/dev/null | grep -v "/\($2\).c$"; }
S="$ROOT/ref"
F="-DSAMPLER=\"$S/src/sampler.c\" -DPOLYFIX=\"$S/src/polyfix.c\" -DSIGN=\"$S/src/sign.c\""
T=$(mktemp -d)
for m in ${MODES:-2 3 5}; do
  $CC -O3 -w $N -DHAETAE_CONFIG_MODE=HAETAE_MODE$m $F -I"$ROOT/tools/perf" -I"$S/include" \
    $(others "$S" 'sampler\|polyfix\|sign') "$ROOT/tools/perf/ecd_count.c" -o "$T/ec" -lm
  $PIN "$T/ec" | sed "s/^/mode$m  /" | tee -a "$OUT"
done
rm -rf "$T"
echo "saved: $OUT"
