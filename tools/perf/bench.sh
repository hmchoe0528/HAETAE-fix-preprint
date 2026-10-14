#!/bin/bash
# Cycle counts of keygen / sign / verify for given trees (default: v1.1.2, the AVX2
# release with the interface of v1.1.2, and the current tree), ref and avx2, all
# three parameter sets.
#
#   tools/perf/bench.sh setup            # Linux, needs sudo: Turbo Boost off, SMT off,
#                                        # performance governor
#   tools/perf/bench.sh [tree ...]       # e.g. tools/perf/bench.sh baselines/haetae-avx2-2024-07-04 current
#                                        # trees as in copy_tree of tools/perf/common.sh
#
# Environment: CC (default gcc), CORE (default: tools/perf/common.sh), IMPLS (default "ref avx2"), OUT (result file),
# RUNS (default 2, repetitions of each measurement),
# REF_FLAGS (default "-O3", as the Release build of ref/),
# AVX_FLAGS (default "-O3 -fomit-frame-pointer -mavx2 -maes -march=native", as avx2/CMakeLists.txt).
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
CC=${CC:-gcc}
. "$ROOT/tools/perf/common.sh"
IMPLS=${IMPLS:-ref avx2}
REF_FLAGS=${REF_FLAGS:--O3}
AVX_FLAGS=${AVX_FLAGS:--O3 -fomit-frame-pointer -mavx2 -maes -march=native}
CPU=/sys/devices/system/cpu

if [ "$1" = setup ]; then
  sudo sysctl -q kernel.perf_event_paranoid=1 # the benchmark reads the cycle counter
  echo 1 | sudo tee $CPU/intel_pstate/no_turbo >/dev/null
  # governor first: the files of the CPUs that SMT-off takes offline are not writable
  for g in $CPU/cpu*/cpufreq/scaling_governor; do echo performance | sudo tee "$g" >/dev/null 2>&1 || true; done
  [ "$(cat $CPU/smt/control)" = off ] || echo off | sudo tee $CPU/smt/control >/dev/null
  CORE=${CORE_USER:-$(pick_core)} # the online cores changed
  echo "no_turbo=$(cat $CPU/intel_pstate/no_turbo) smt=$(cat $CPU/smt/control) governor=$(cat $CPU/cpu$CORE/cpufreq/scaling_governor) (core $CORE)"
  exit 0
fi


TREES=${*:-$BASE_REF avx2-aligned current}
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/bench-$(date +%Y%m%d-%H%M%S).txt}
T=$(mktemp -d)
{
  echo "# $(date)"
  if [ -r /proc/cpuinfo ]; then echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"
  else echo "# cpu: $(sysctl -n machdep.cpu.brand_string)"; fi
  echo "# kernel: $(uname -srm)"
  echo "# compiler: $($CC --version | head -1)"
  [ -r $CPU/intel_pstate/no_turbo ] && echo "# no_turbo=$(cat $CPU/intel_pstate/no_turbo) smt=$(cat $CPU/smt/control) governor=$(cat $CPU/cpu$CORE/cpufreq/scaling_governor)"
  [ -r $CPU/cpu$CORE/cpufreq/base_frequency ] && echo "# base_frequency=$(cat $CPU/cpu$CORE/cpufreq/base_frequency) kHz, scaling_max_freq=$(cat $CPU/cpu$CORE/cpufreq/scaling_max_freq) kHz, perf_event_paranoid=$(cat /proc/sys/kernel/perf_event_paranoid)"
  echo "# flags: ref '$REF_FLAGS', avx2 '$AVX_FLAGS'; core $CORE"
} | tee "$OUT"
[ -r $CPU/intel_pstate/no_turbo ] && [ "$(cat $CPU/intel_pstate/no_turbo)" != 1 ] &&
  echo "WARNING: Turbo Boost is on (run: tools/perf/bench.sh setup)" | tee -a "$OUT"

PIN=""
command -v taskset >/dev/null && PIN="taskset -c $CORE"
for tree in $TREES; do
  rev=$(basename "$tree"); id=-
  [ "$tree" = current ] && id=$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo -)
  mkdir -p "$T/$rev" && impls=$(copy_tree "$tree" "$T/$rev")
  for impl in $impls; do
    case " $IMPLS " in *" $impl "*) ;; *) continue ;; esac
    [ $impl = avx2 ] && [ "$(uname -m)" != x86_64 ] && continue
    [ $impl = avx2 ] && ! grep -qw avx2 /proc/cpuinfo 2>/dev/null && { echo "$rev avx2: skipped (no AVX2 support on this CPU)"; continue; }
    for m in 2 3 5; do
      S="$T/$rev/$impl"
      NOCTX=""
      grep -qs ctxlen "$S/include/api.h" "$S/include/sign.h" || NOCTX="-DNOCTX" # API of the 2024-07-04 AVX2 release
      if [ $impl = ref ]; then
        $CC $REF_FLAGS $NOCTX -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/tools/perf" -I"$S/include" "$S"/src/*.c \
          "$ROOT/tools/perf/bench.c" -o "$T/b"
      else
        SRCS=$(ls "$S"/src/*.c "$S"/src/*.S)
        # the 2024-07-04 release draws randomness from an OpenSSL-based DRBG: use the OS source instead
        grep -q openssl "$S/src/randombytes.c" && SRCS="$(echo "$SRCS" | grep -v '/randombytes.c$') $ROOT/avx2/src/randombytes.c"
        $CC $AVX_FLAGS $NOCTX -w -DAVX -DHAETAE_MODE=$m -I"$ROOT/tools/perf" -I"$S/include" $SRCS \
          "$ROOT/tools/perf/bench.c" -o "$T/b"
      fi
      for run in $(seq "${RUNS:-2}"); do # repeated runs should agree within about 1%
        printf "%-18s %-7s %-4s mode%s  %s\n" "$rev" "$id" $impl $m "$($PIN "$T/b")" | tee -a "$OUT"
      done
      tail -1 "$OUT" | grep -q "TSC ticks" && echo "WARNING: no cycle counter (run: tools/perf/bench.sh setup); TSC ticks are not core cycles on this machine" | tee -a "$OUT"
    done
  done
done
rm -rf "$T"
echo "saved: $OUT"
