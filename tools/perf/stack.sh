#!/bin/bash
# Memory of keygen / sign / verify for given trees (default: v1.1.2, v1.2.0, the
# AVX2 release with the interface of v1.1.2, and the current tree), ref and avx2,
# all three parameter sets: peak stack (tools/perf/stack.c, stack painting), static
# data of the library (size of its object files) and its largest stack frames
# (-fstack-usage). The implementations do not allocate on the heap.
#
#   tools/perf/stack.sh [tree ...]       # e.g. tools/perf/stack.sh baselines/haetae-1.2.0-ref current
#                                        # trees as in copy_tree of tools/perf/common.sh
#
# Environment: CC (default gcc), IMPLS (default "ref avx2"), OUT (result file),
# FRAMES (default 3, largest frames listed), REF_FLAGS, AVX_FLAGS (as tools/perf/bench.sh;
# e.g. REF_FLAGS="-O3 -DKGEN=100 -DKEYS=10 -DSIGS=10" for fewer runs than tools/perf/stack.c).
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
CC=${CC:-gcc}
. "$ROOT/tools/perf/common.sh"
IMPLS=${IMPLS:-ref avx2}
REF_FLAGS=${REF_FLAGS:--O3}
AVX_FLAGS=${AVX_FLAGS:--O3 -fomit-frame-pointer -mavx2 -maes -march=native}
FRAMES=${FRAMES:-3}

TREES=${*:-$BASE_REF baselines/haetae-1.2.0-ref avx2-aligned current}
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/stack-$(date +%Y%m%d-%H%M%S).txt}
T=$(mktemp -d)
{
  echo "# $(date)"
  echo "# kernel: $(uname -srm)"
  echo "# compiler: $($CC --version | head -1)"
  echo "# flags: ref '$REF_FLAGS', avx2 '$AVX_FLAGS'"
  echo "# static: text (code and constant tables) / data / bss of the library objects, in bytes"
} | tee "$OUT"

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
        FLAGS="$REF_FLAGS $NOCTX -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m"
        SRCS=$(ls "$S"/src/*.c)
      else
        FLAGS="$AVX_FLAGS $NOCTX -w -DAVX -DHAETAE_MODE=$m"
        SRCS=$(ls "$S"/src/*.c "$S"/src/*.S)
        # the 2024-07-04 release draws randomness from an OpenSSL-based DRBG: use the OS source instead
        grep -q openssl "$S/src/randombytes.c" && SRCS="$(echo "$SRCS" | grep -v '/randombytes.c$') $ROOT/avx2/src/randombytes.c"
      fi
      O="$T/obj" && rm -rf "$O" && mkdir "$O"
      for f in $SRCS; do
        $CC $FLAGS -fstack-usage -I"$S/include" -c "$f" -o "$O/$(basename "${f%.*}").o"
      done
      $CC $FLAGS -I"$S/include" "$O"/*.o "$ROOT/tools/perf/stack.c" -lpthread -o "$T/s"
      # Berkeley format on Linux (text data bss); __TEXT __DATA __OBJC others on macOS
      static=$(size "$O"/*.o | awk 'NR > 1 { t += $1; d += $2; b += $3 } END { printf "%d / %d / %d", t, d, b }')
      [ "$(uname)" = Darwin ] && static=$(size "$O"/*.o | awk 'NR > 1 { t += $1; d += $2 } END { printf "%d / %d (__TEXT / __DATA)", t, d }')
      frames=$(cat "$O"/*.su 2>/dev/null | sort -t$'\t' -k2,2nr | head -"$FRAMES" |
        awk -F'\t' '{ n = split($1, a, ":"); printf "%s%s %s", (NR > 1 ? ", " : ""), a[n], $2 }')
      printf "%-18s %-7s %-4s mode%s  %s  static %s  frames: %s\n" "$rev" "$id" $impl $m "$("$T/s")" \
        "$static" "$frames" | tee -a "$OUT"
    done
  done
done
rm -rf "$T"
echo "saved: $OUT"
