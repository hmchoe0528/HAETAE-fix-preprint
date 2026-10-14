#!/bin/bash
# Per-sample cost of the scalar Gaussian sampler (whole sampler, randomness,
# CDT), for the baseline and the current tree, and the candidate 83-bit CDT
# comparisons (tools/perf/sampler_bench.c), for each available compiler and
# for the default and native flags.
# Baselines: v1.1.2 and the AVX2 release with the interface of v1.1.2 (tools/perf/common.sh).
# usage: tools/perf/bench_sampler.sh
# Environment: CORE (default 2, for taskset), OUT (result file).
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
. "$ROOT/tools/perf/common.sh"
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/sampler-$(date +%Y%m%d-%H%M%S).txt}
T=$(mktemp -d)
mkdir -p "$T/orig" && copy_tree "$BASE_REF" "$T/orig" >/dev/null
PIN=""
command -v taskset >/dev/null && PIN="taskset -c $CORE"
{
  echo "# $(date)"
  if [ -r /proc/cpuinfo ]; then echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"; fi
  echo "# kernel: $(uname -srm); baselines $BASE_REF, avx2-aligned; core $CORE"
} | tee "$OUT"
for cc in gcc clang; do
  command -v $cc >/dev/null || continue
  for flags in "-O3" "-O3 -march=native"; do
    echo "== $($cc --version | head -1), $flags" | tee -a "$OUT"
    for v in orig current; do
      if [ $v = orig ]; then S="$T/orig/ref"; D="-DORIG"; else S="$ROOT/ref"; D=""; fi
      $cc $flags -w -DHAETAE_CONFIG_MODE=HAETAE_MODE2 $D -DSAMPLER="\"$S/src/sampler.c\"" \
        -I"$ROOT/tools/perf" -I"$S/include" $(ls "$S"/src/*.c | grep -v '/sampler.c$') \
        "$ROOT/tools/perf/sampler_bench.c" -o "$T/sb"
      echo " $v" | tee -a "$OUT"
      $PIN "$T/sb" | tee -a "$OUT"
    done
  done
done
if [ -z "$AVX_ARCH" ] && ! grep -qw avx2 /proc/cpuinfo 2>/dev/null; then # AVX_ARCH="-arch x86_64" on macOS (Rosetta)
  echo "== avx2: skipped (no AVX2 support on this CPU)" | tee -a "$OUT"
else
  mkdir -p "$T/origa" && copy_tree avx2-aligned "$T/origa" >/dev/null
  for cc in gcc clang; do
    command -v $cc >/dev/null || continue
    for flags in "-O3 -fomit-frame-pointer -mavx2 -maes -march=native" "-O3 -fomit-frame-pointer -mavx2 -maes -march=haswell"; do
      [ -n "$AVX_ARCH" ] && flags="${flags/-march=native/-march=haswell}"
      echo "== avx2, $($cc --version | head -1), $flags" | tee -a "$OUT"
      for v in orig current; do
        if [ $v = orig ]; then S="$T/origa/avx2"; D="-DORIG"; else S="$ROOT/avx2"; D=""; fi
        $cc $AVX_ARCH $flags -w -DHAETAE_MODE=2 $D -DSAMPLERX4="\"$S/src/samplerx4.c\"" \
          -I"$ROOT/tools/perf" -I"$S/include" $(ls "$S"/src/*.c "$S"/src/*.S | grep -v '/samplerx4.c$') \
          "$ROOT/tools/perf/samplerx4_bench.c" -o "$T/sx"
        echo " $v" | tee -a "$OUT"
        $PIN "$T/sx" | tee -a "$OUT"
      done
    done
  done
fi
rm -rf "$T"
echo "saved: $OUT"
