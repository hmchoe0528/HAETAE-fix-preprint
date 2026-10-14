#!/bin/bash
# Constant-time check with valgrind (Linux x86_64) of the secret-dependent
# computations of signing and key generation (tools/tests/ct_sampler.c):
# scalar base sampler, inverse square root, scaling and singular value (ref
# and avx2 trees), AVX2 sampler steps and AVX2 scaling. Inputs are marked
# undefined; valgrind must report no error.
# usage: tools/tests/ct_sampler.sh
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && cd .. && pwd)
if ! command -v valgrind >/dev/null || [ ! -r /usr/include/valgrind/memcheck.h ]; then
  echo "valgrind not available (Linux: sudo apt install -y valgrind)"; exit 2
fi
T=$(mktemp -d)
status=0
# the output is also saved
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/ct-$(date +%Y%m%d-%H%M%S).txt}
exec > >(tee "$OUT") 2>&1
echo "# $(date); commit $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo -); valgrind $(valgrind --version)"
run() { # label, compiler command...
  local label=$1; shift
  if ! "$@" -o "$T/v" 2>"$T/cc.err"; then echo "$label: BUILD FAILED"; head -5 "$T/cc.err"; status=1; return; fi
  if valgrind -q --error-exitcode=9 "$T/v" >"$T/v.out" 2>&1; then echo "$label: no secret-dependent branch or index"
  else echo "$label: REPORTED"; grep -v "^scalar\|^vector\|^scaling" "$T/v.out" | head -14; status=1; fi
}
R="$ROOT/ref"; A="$ROOT/avx2"; C="$HERE/ct_sampler.c"
AVX2=1; grep -qw avx2 /proc/cpuinfo 2>/dev/null || { AVX2=""; echo "avx2 builds skipped (no AVX2 support on this CPU)"; }
for cc in gcc clang; do
  command -v $cc >/dev/null || continue
  # -march=native: the build of the reference code also reported in the paper (the compiler
  # may vectorize; on CPUs with AVX-512 valgrind cannot decode the code and reports it)
  for opt in "-O2" "-O3" "-Os" "-O3 -march=native"; do
    run "ref scalar $cc $opt" $cc $opt -g -w -DCT_VALGRIND -DCT_SCALAR -DHAETAE_CONFIG_MODE=HAETAE_MODE2 \
      -DSAMPLER="\"$R/src/sampler.c\"" -I"$R/include" $(ls "$R"/src/*.c | grep -v '/sampler.c$') "$C"
  done
  # -march=haswell: AVX2 only; -march=native: the flags of the benchmark
  [ -n "$AVX2" ] || continue
  for opt in "-O2 -march=haswell" "-O3 -march=haswell" "-O3 -march=native"; do
    F="$opt -g -w -mavx2 -maes -DCT_VALGRIND -DHAETAE_MODE=2 -DAVX -I$A/include"
    run "avx2 scalar $cc $opt" $cc $F -DCT_SCALAR -DSAMPLER="\"$A/src/sampler.c\"" \
      $(ls "$A"/src/*.c "$A"/src/*.S | grep -v '/sampler.c$') "$C"
    run "avx2 vector sampler $cc $opt" $cc $F -DCT_VECTOR -DSAMPLERX4="\"$A/src/samplerx4.c\"" \
      $(ls "$A"/src/*.c "$A"/src/*.S | grep -v '/samplerx4.c$') "$C"
    run "avx2 scaling $cc $opt" $cc $F -DCT_SCALING -DPOLYFIX="\"$A/src/polyfix.c\"" \
      $(ls "$A"/src/*.c "$A"/src/*.S | grep -v '/polyfix.c$') "$C"
  done
done
rm -rf "$T"
exit $status
