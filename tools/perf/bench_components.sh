#!/bin/bash
# Components of the signing time (tools/perf/sign_breakdown.c) for the five
# implementations: reference v1.1.2, v1.2.0 and current; AVX2 release of
# 2024-07-04 and current. Same flags as the timing runs of tools/artifact.sh.
# usage: tools/perf/bench_components.sh
# Environment: CC (default gcc), CORE, OUT (result file), KEYS and SIGS
# (default 100 each), MODES (default "2 3 5"), CDT_NOINLINE=1 (CDT lookup out of line, see sign_breakdown.c),
# AVX_ARCH="-arch x86_64" with AVX_MARCH=haswell on macOS (Rosetta, to test the build).
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
CC=${CC:-gcc}
. "$ROOT/tools/perf/common.sh"
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/components-$(date +%Y%m%d-%H%M%S).txt}
N="-DKEYS=${KEYS:-100} -DSIGS=${SIGS:-100}"
[ -n "$CDT_NOINLINE" ] && N="$N -DCDT_NOINLINE"
T=$(mktemp -d)
mkdir -p "$T/v112" "$T/a2024"
copy_tree "$BASE_REF" "$T/v112" >/dev/null
copy_tree "$BASE_AVX2" "$T/a2024" >/dev/null
PIN=""
command -v taskset >/dev/null && PIN="taskset -c $CORE"
{
  echo "# $(date)"
  if [ -r /proc/cpuinfo ]; then echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"; fi
  echo "# kernel: $(uname -srm); compiler: $($CC --version | head -1); core $CORE"
  [ -n "$CDT_NOINLINE" ] && echo "# CDT lookup out of line (CDT_NOINLINE)"
  echo "# ref: -O3; avx2: -O3 -fomit-frame-pointer -mavx2 -maes -march=${AVX_MARCH:-native}"
} | tee "$OUT"
others() { ls "$1"/src/*.c "$1"/src/*.S 2>/dev/null | grep -v "/\($2\).c$"; }
run() { # label, tree, ref|avx2, mode, extra flags
  local S=$2 F="-DSAMPLER=\"$2/src/sampler.c\" -DPOLYFIX=\"$2/src/polyfix.c\" -DSIGN=\"$2/src/sign.c\""
  if [ "$3" = ref ]; then
    $CC -O3 -w $N $5 -DHAETAE_CONFIG_MODE=HAETAE_MODE$4 $F -I"$ROOT/tools/perf" -I"$S/include" \
      $(others "$S" 'sampler\|polyfix\|sign') "$ROOT/tools/perf/sign_breakdown.c" -o "$T/sb"
  else
    F=${F/sampler.c/samplerx4.c}
    SRCS=$(others "$S" 'samplerx4\|polyfix\|sign')
    # the 2024-07-04 release draws randomness from an OpenSSL-based DRBG: use the OS source instead
    grep -q openssl "$S/src/randombytes.c" && SRCS="$(echo "$SRCS" | grep -v '/randombytes.c$') $ROOT/avx2/src/randombytes.c"
    $CC $AVX_ARCH -O3 -fomit-frame-pointer -mavx2 -maes -march=${AVX_MARCH:-native} -w -DAVX $N $5 -DHAETAE_MODE=$4 $F \
      -I"$ROOT/tools/perf" -I"$S/include" $SRCS "$ROOT/tools/perf/sign_breakdown.c" -o "$T/sb"
  fi
  $PIN "$T/sb" | sed "s/^/$(printf '%-10s %-4s mode%s' "$1" "$3" "$4")  /" | tee -a "$OUT"
}
AVX2=1; [ -z "$AVX_ARCH" ] && ! grep -qw avx2 /proc/cpuinfo 2>/dev/null && { AVX2=""; echo "# avx2: skipped (no AVX2 support on this CPU)" | tee -a "$OUT"; }
for m in ${MODES:-2 3 5}; do
  run v1.1.2 "$T/v112/ref" ref $m -DCDT16
  run v1.2.0 "$ROOT/baselines/haetae-1.2.0-ref" ref $m
  run current "$ROOT/ref" ref $m
  if [ -n "$AVX2" ]; then
    run 2024-07-04 "$T/a2024/avx2" avx2 $m "-DCDT16 -DNOCTX"
    run current "$ROOT/avx2" avx2 $m
  fi
done
rm -rf "$T"
echo "saved: $OUT"
