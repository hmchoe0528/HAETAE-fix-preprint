#!/bin/bash
# Key generation only, with many keys (its median over 1000 keys varies by
# several percent between runs, because of the rejection loop): the baseline
# (v1.1.2 ref, AVX2 release of 2024-07-04) and the current tree.
# usage: tools/perf/bench_keygen.sh [keys=20000]
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
N=${1:-20000}
D="-DKGEN=$N -DKEYS=1 -DSIGS=1"
export REF_FLAGS="-O3 $D" AVX_FLAGS="-O3 -fomit-frame-pointer -mavx2 -maes -march=native $D"
IMPLS=ref "$ROOT/tools/perf/bench.sh" baselines/haetae-1.1.2-ref current
IMPLS=avx2 "$ROOT/tools/perf/bench.sh" baselines/haetae-avx2-2024-07-04 current
