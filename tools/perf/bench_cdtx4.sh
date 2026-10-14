#!/bin/bash
# Candidate implementations of the AVX2 CDT step and instruction throughput
# probes (tools/perf/cdtx4_variants.c), for gcc and clang, native and AVX2-only
# flags. Also saves the compiled code of the first configuration of each
# compiler to results/asm-cdtx4-<cc>.s.
# usage: tools/perf/bench_cdtx4.sh      Environment: CORE, OUT, AVX_ARCH ("-arch x86_64" on macOS).
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
. "$ROOT/tools/perf/common.sh"
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/cdtx4-$(date +%Y%m%d-%H%M%S).txt}
T=$(mktemp -d)
S="$ROOT/avx2"
PIN=""
command -v taskset >/dev/null && PIN="taskset -c $CORE"
{
  echo "# $(date)"
  if [ -r /proc/cpuinfo ]; then echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"; fi
  echo "# kernel: $(uname -srm); commit $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo -); core $CORE"
} | tee "$OUT"
MARCHS="native haswell"
[ -n "$AVX_ARCH" ] && MARCHS="haswell"
for cc in gcc clang; do
  command -v $cc >/dev/null || continue
  first=1
  for march in $MARCHS; do
    F="$AVX_ARCH -O3 -fomit-frame-pointer -mavx2 -maes -march=$march -w -DHAETAE_MODE=2 -I$ROOT/tools/perf -I$S/include"
    echo "== $($cc --version | head -1), -march=$march" | tee -a "$OUT"
    $cc $F -DSAMPLERX4="\"$S/src/samplerx4.c\"" $(ls "$S"/src/*.c "$S"/src/*.S | grep -v '/samplerx4.c$') \
      "$ROOT/tools/perf/cdtx4_variants.c" -o "$T/cx"
    $PIN "$T/cx" | tee -a "$OUT"
    if [ $first = 1 ]; then
      $cc $F -DSAMPLERX4="\"$S/src/samplerx4.c\"" -S "$ROOT/tools/perf/cdtx4_variants.c" -o "$ROOT/results/asm-cdtx4-$cc.s"
      first=0
    fi
  done
done
rm -rf "$T"
echo "saved: $OUT"
