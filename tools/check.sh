#!/bin/bash
# Runs the functional tests on the current tree
# (Linux x86_64 with AVX2: clang, gcc, python3, libssl-dev; on macOS the AVX2
# code runs as x86_64 under Rosetta 2). A test whose source file is not in the
# tree is skipped. usage: tools/check.sh [keys-per-mode]
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
KEYS=${1:-200000}
OUT=$(mktemp -d)
TOOLS="$ROOT/tools"
if [ "$(uname)" = Darwin ]; then X="-arch x86_64"; RNG="$TOOLS/kat/rng_commoncrypto.c"; LIBS=""
else X=""; RNG="$ROOT/avx2/kat/rng.c"; LIBS="-lcrypto"; grep -qw avx2 /proc/cpuinfo || { echo "no AVX2 support on this CPU"; exit 1; }; fi
sha() { if command -v sha256sum >/dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }

kat_hashes() { (cd "$1" && for m in 2 3 5; do ./kat$m >/dev/null; done &&
                sha *.rsp | awk '{print substr($1,1,16)}' | tr '\n' ' '); }

echo "== KAT"
"$TOOLS/kat/build_kat.sh" "$ROOT/ref" "$OUT/kat-ref" ref
REF=$(kat_hashes "$OUT/kat-ref")
echo "ref : $REF"
if [ -f "$ROOT/avx2/kat/kat_api.h" ]; then
  "$TOOLS/kat/build_kat.sh" "$ROOT/avx2" "$OUT/kat-avx2" avx2
  AVX=$(kat_hashes "$OUT/kat-avx2")
  echo "avx2: $AVX"
  [ "$REF" = "$AVX" ] && echo "avx2 KAT == ref KAT" || { echo "avx2 KAT != ref KAT"; exit 1; }
else
  echo "avx2: KAT generator of v1.1.2 not present yet (skipped)"
fi

if [ -f "$TOOLS/tests/exp_avx_test.c" ] && grep -q smulh48c_avx "$ROOT/avx2/src/samplerx4.c"; then
  echo "== AVX2 ceiling product and exponential vs 128-bit reference (tools/tests/exp_avx_test.c)"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=2 -I"$ROOT/avx2/include" \
    $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S | grep -v samplerx4.c) \
    "$TOOLS/tests/exp_avx_test.c" -o "$OUT/exptest"
  "$OUT/exptest"
fi

if [ -f "$TOOLS/tests/sampler_avx_test.c" ] && grep -q sample_gauss83_x4 "$ROOT/avx2/src/samplerx4.c"; then
  echo "== AVX2 CDT and candidates vs scalar (tools/tests/sampler_avx_test.c)"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=2 -I"$ROOT/avx2/include" \
    $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S | grep -v samplerx4.c) \
    "$TOOLS/tests/sampler_avx_test.c" -o "$OUT/samptest"
  "$OUT/samptest"
fi

if [ -f "$TOOLS/tests/mulrnd_avx_test.c" ] && grep -q mul_rnd13_avx "$ROOT/avx2/src/polyfix.c"; then
  echo "== AVX2 full-precision scaling vs scalar (tools/tests/mulrnd_avx_test.c)"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=2 -I"$ROOT/avx2/include" \
    $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S | grep -v polyfix.c) \
    "$TOOLS/tests/mulrnd_avx_test.c" -o "$OUT/mrtest"
  "$OUT/mrtest"
fi

if [ -f "$TOOLS/tests/cdt_scalar_test.c" ] && grep -q CDT83_LO "$ROOT/ref/src/sampler.c"; then
  echo "== scalar CDT lookup vs the 128-bit definition (tools/tests/cdt_scalar_test.c)"
  clang -O2 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE2 -DSAMPLER="\"$ROOT/ref/src/sampler.c\"" -I"$ROOT/ref/include" \
    $(ls "$ROOT"/ref/src/*.c | grep -v '/sampler.c$') "$TOOLS/tests/cdt_scalar_test.c" -o "$OUT/cdtr"
  printf "ref : "; "$OUT/cdtr"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=2 -DSAMPLER="\"$ROOT/avx2/src/sampler.c\"" -I"$ROOT/avx2/include" \
    $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S | grep -v '/sampler.c$') "$TOOLS/tests/cdt_scalar_test.c" -o "$OUT/cdta"
  printf "avx2: "; "$OUT/cdta"
  echo "== scalar CDT lookup, conditional branches (tools/tests/ct_cdt.sh)"
  "$TOOLS/tests/ct_cdt.sh" | grep -c "0 not on a loop counter" | sed 's/$/ builds: only loop-counter branches/'
fi

echo "== sign/verify tests (ref/test/main.c, avx2/test/main.c)"
for m in 2 3 5; do
  clang -O2 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" $(ls "$ROOT"/ref/src/*.c) \
    "$ROOT/ref/test/main.c" -o "$OUT/reftest$m"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=$m -I"$ROOT/avx2/include" \
    $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S) "$ROOT/avx2/test/main.c" -o "$OUT/avxtest$m"
  "$OUT/reftest$m" >/dev/null && "$OUT/avxtest$m" >/dev/null && echo "mode$m: pass" || { echo "mode$m: FAIL"; exit 1; }
done

if [ -f "$TOOLS/tests/hyperball_test.c" ]; then
  echo "== hyperball samples, ref vs avx2 (tools/tests/hyperball_test.c, 2000 seeds)"
  for m in 2 3 5; do
    clang -O2 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" $(ls "$ROOT"/ref/src/*.c) \
      "$TOOLS/tests/hyperball_test.c" -o "$OUT/hbr$m"
    clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=$m -I"$ROOT/avx2/include" \
      $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S) "$TOOLS/tests/hyperball_test.c" -o "$OUT/hba$m"
    "$OUT/hbr$m" 2000 > "$OUT/hbr$m.txt"; "$OUT/hba$m" 2000 > "$OUT/hba$m.txt"
    cmp -s "$OUT/hbr$m.txt" "$OUT/hba$m.txt" && echo "mode$m: identical" || { echo "mode$m: DIFFERENT"; exit 1; }
  done
fi

if [ -f "$TOOLS/tests/newton_test.c" ] && grep -q fixpoint_newton_invsqrt_scaled "$ROOT/ref/src/fixpoint.c"; then
  echo "== rescaled Newton iteration, relative error over ||g||^2 in [(d+2)/4, 2(d+2)] (tools/tests/newton_test.c)"
  for m in 2 3 5; do
    clang -O2 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" $(ls "$ROOT"/ref/src/*.c) \
      "$TOOLS/tests/newton_test.c" -o "$OUT/nt$m"
    "$OUT/nt$m" 40000 | python3 "$TOOLS/tests/newton_check.py"
  done
fi

echo "== singular value, ref vs avx2 (tools/tests/sv_test.c)"
for m in 2 3 5; do
  clang -O2 -w -DREF_API -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" \
    $(ls "$ROOT"/ref/src/*.c) "$TOOLS/tests/sv_test.c" -o "$OUT/sv_ref$m"
  clang $X -march=haswell -maes -O2 -w -DHAETAE_MODE=$m -I"$ROOT/avx2/include" \
    -I"$ROOT/avx2/kat" -I"$TOOLS/kat" $(ls "$ROOT"/avx2/src/*.c "$ROOT"/avx2/src/*.S | grep -v randombytes.c) \
    "$RNG" "$TOOLS/tests/sv_test.c" $LIBS -o "$OUT/sv_avx$m"
  "$OUT/sv_ref$m" > "$OUT/svr$m"; "$OUT/sv_avx$m" > "$OUT/sva$m"
  cmp -s "$OUT/svr$m" "$OUT/sva$m" && echo "mode$m: identical" || echo "mode$m: DIFFERENT"
done

echo "== singular value ties, ref ($KEYS keys per mode; tools/tests/sv_tie_repro.c)"
for m in 2 3 5; do
  clang -O2 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" \
    $(ls "$ROOT"/ref/src/*.c) "$TOOLS/tests/sv_tie_repro.c" -o "$OUT/svtie$m"
  "$OUT/svtie$m" "$KEYS" | tail -1
done
rm -rf "$OUT"
