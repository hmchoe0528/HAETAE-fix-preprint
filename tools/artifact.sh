#!/bin/bash
# One run that produces everything reported in the paper, on a Linux x86_64
# machine, into results/artifact-<date>[-quick]/:
#   00-environment.txt     CPU, OS, compilers, flags, frequency settings
#   01-kat.txt             known-answer tests: ref, avx2, public v1.2.0
#   02-equality.txt        ref == avx2 on this CPU; keys and signatures against v1.2.0
#   03-constant-time.txt   branches of the scalar CDT lookup; valgrind with undefined inputs
#   04-timing-*.txt        cycles of keygen / sign / verify (baselines and current)
#   05-sampler.txt         per-sample cost of the samplers
#   06-components.txt      signing time split into randomness, CDT lookup, rest of the sampler, scaling, rest
#   07-stack.txt           peak stack of keygen / sign / verify (baselines and current)
#   SUMMARY.txt            pass/fail of the steps and the table of medians and ratios
# A failing step does not stop the following ones. The current tree (ref/,
# avx2/) is measured; the baselines are the directories of baselines/.
# usage: tools/artifact.sh [quick]        quick: fewer keys, signatures and seeds
ROOT=$(cd "$(dirname "$0")/.." && pwd)
if [ -z "$INHIBITED" ] && command -v systemd-inhibit >/dev/null; then
  exec env INHIBITED=1 systemd-inhibit --what=idle:sleep --why="HAETAE artifact run" "$0" "$@"
fi
cd "$ROOT"
. tools/perf/common.sh
QUICK=""; [ "$1" = quick ] && QUICK=1
C=$(git rev-parse --short HEAD 2>/dev/null)
D=results/artifact-$(date +%Y%m%d-%H%M%S)${QUICK:+-quick}
mkdir -p "$D"
S="$D/SUMMARY.txt"
: >"$S"
AVX2=1; grep -qw avx2 /proc/cpuinfo 2>/dev/null || AVX2=""
[ -n "$AVX2" ] || echo "no AVX2 support on this CPU: the avx2 steps and the avx2 parts of the other steps are skipped" | tee -a "$S"
step() { # file, label, command...
  local out="$D/$1" label=$2 rc; shift 2
  echo "#### $label ($(date +%H:%M:%S))"
  { echo "# $label"; echo "# command: $*"; } >>"$out"
  if [ -x "$1" ] && command -v timeout >/dev/null; then timeout "${STEP_TIMEOUT:-10800}" "$@" 2>&1 | tee -a "$out"
  else "$@" 2>&1 | tee -a "$out"; fi
  rc=${PIPESTATUS[0]}
  printf "%-6s %s (%s)\n" "$([ "$rc" = 0 ] && echo ok || echo "FAIL")" "$label" "$1" >>"$S"
}
avx2_step() { # as step; needs AVX2
  if [ -n "$AVX2" ]; then step "$@"; else printf "%-6s %s (no AVX2 support on this CPU)\n" skip "$2" >>"$S"; fi
}
environment() {
  echo "date: $(date -u)"
  [ -n "$C" ] && echo "commit: $(git rev-parse HEAD) ($(git status --porcelain --untracked-files=no | wc -l | tr -d ' ') modified tracked files)"
  echo "baselines: $BASE_REF, $BASE_AVX2 (avx2-aligned: with tools/perf/avx2-aligned.diff), baselines/haetae-1.2.0-ref"
  echo "kernel: $(uname -srm)"
  [ -r /etc/os-release ] && echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"
  for t in gcc clang valgrind perf; do command -v $t >/dev/null && echo "$t: $($t --version 2>&1 | head -1)"; done
  command -v openssl >/dev/null && echo "openssl: $(openssl version)"
  echo "benchmark core: $CORE"
  echo "-- lscpu"; lscpu 2>/dev/null | grep -E "Model name|Architecture|^CPU\(s\)|Thread|Core|Socket|MHz|Flags" | sed 's/^/   /' | cut -c1-600
}

step 00-environment.txt "benchmark settings (Turbo Boost off, SMT off, performance governor)" tools/perf/bench.sh setup
. tools/perf/common.sh # the online cores changed
step 00-environment.txt "environment" environment
OUT="$D/00-frequency.txt" step 00-environment.txt "frequency of the benchmark core under load" tools/perf/sysinfo.sh

step 01-kat.txt "known-answer tests" tools/kat/check_kat.sh

avx2_step 02-equality.txt "ref == avx2 on this CPU" tools/tests/equal_ref_avx2.sh ${QUICK:+100}
step 02-equality.txt "keys and signatures against the public v1.2.0" tools/tests/diff_v120.sh baselines/haetae-1.2.0-ref ${QUICK:+2000 100 10}

step 03-constant-time.txt "scalar CDT lookup: branches and valgrind" tools/tests/ct_cdt.sh
OUT="$D/03-valgrind.txt" step 03-constant-time.txt "valgrind with undefined inputs (the clang -Os report in minmax is code of v1.1.2)" tools/tests/ct_sampler.sh

if [ -n "$QUICK" ]; then N="-DKEYS=20 -DKGEN=100"; G="-DKGEN=500 -DKEYS=1 -DSIGS=1"; export RUNS=1
else N=""; G="-DKGEN=20000 -DKEYS=1 -DSIGS=1"; fi
AVXF="-O3 -fomit-frame-pointer -mavx2 -maes -march=native"
OUT="$D/04-timing-ref.txt" IMPLS=ref REF_FLAGS="-O3 $N" step 04-timing.log "timing, ref (-O3): v1.1.2, v1.2.0, current" tools/perf/bench.sh $BASE_REF baselines/haetae-1.2.0-ref current
OUT="$D/04-timing-ref-native.txt" IMPLS=ref REF_FLAGS="-O3 -march=native $N" step 04-timing.log "timing, ref (-O3 -march=native): v1.1.2, v1.2.0, current" tools/perf/bench.sh $BASE_REF baselines/haetae-1.2.0-ref current
OUT="$D/04-timing-avx2.txt" IMPLS=avx2 AVX_FLAGS="$AVXF $N" avx2_step 04-timing.log "timing, avx2: release of 2024-07-04, current" tools/perf/bench.sh $BASE_AVX2 current
OUT="$D/04-timing-avx2-aligned.txt" IMPLS=avx2 AVX_FLAGS="$AVXF $N" avx2_step 04-timing.log "timing, avx2: release of 2024-07-04 with the interface of v1.1.2" tools/perf/bench.sh avx2-aligned
OUT="$D/04-keygen-ref.txt" IMPLS=ref REF_FLAGS="-O3 $G" step 04-timing.log "key generation, ref: v1.1.2, current" tools/perf/bench.sh $BASE_REF current
OUT="$D/04-keygen-avx2.txt" IMPLS=avx2 AVX_FLAGS="$AVXF $G" avx2_step 04-timing.log "key generation, avx2: release of 2024-07-04, current" tools/perf/bench.sh $BASE_AVX2 current
OUT="$D/05-sampler.txt" step 05-sampler.log "per-sample cost of the samplers" tools/perf/bench_sampler.sh
OUT="$D/06-components.txt" KEYS=${QUICK:+10} step 06-components.log "components of the signing time" tools/perf/bench_components.sh
M=""; [ -n "$QUICK" ] && M="-DKGEN=500 -DKEYS=10 -DSIGS=10"
OUT="$D/07-stack.txt" REF_FLAGS="-O3 $M" AVX_FLAGS="$AVXF $M" step 07-stack.log "peak stack: v1.1.2, v1.2.0, avx2-aligned, current" tools/perf/stack.sh

{
  echo
  echo "Tables (10^3 cycles, medians; columns HAETAE-120 / -180 / -260)."
  python3 tools/perf/summary.py "$D"/04-timing-ref.txt "$D"/04-timing-ref-native.txt "$D"/04-timing-avx2.txt \
    "$D"/04-timing-avx2-aligned.txt "$D"/04-keygen-ref.txt "$D"/04-keygen-avx2.txt
} >>"$S" 2>&1
echo; echo "==== $S"; cat "$S"
echo "results in $D"
