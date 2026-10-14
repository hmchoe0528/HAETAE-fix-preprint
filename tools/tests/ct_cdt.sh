#!/bin/bash
# Constant-time checks of the scalar CDT lookup sample_gauss83 (ref and avx2/src/sampler.c).
# Static: lists the conditional branches of the compiled lookup; every one should
#   be a loop counter compared with a constant (data-independent trip counts).
#   Compilers may instead compare a table pointer with its end (register with
#   register); such branches are listed for inspection.
# Dynamic (Linux with valgrind): the input is marked undefined; valgrind must
#   report no error (no branch or memory index depends on it). When it runs,
#   it decides the exit status; otherwise the static check does.
# usage: tools/tests/ct_cdt.sh
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && cd .. && pwd)
T=$(mktemp -d)
status=0
dyn=""
if [ "$(uname)" = Darwin ]; then TARGETS="clang:x86_64 clang:arm64"; else TARGETS="gcc: clang:"; fi

for impl in ref avx2; do
  S="$ROOT/$impl"
  if [ $impl = ref ]; then D="-DHAETAE_CONFIG_MODE=HAETAE_MODE2"; else D="-DHAETAE_MODE=2 -mavx2 -maes"; fi
  for t in $TARGETS; do
    cc=${t%%:*}; a=${t#*:}; arch=${a:+-arch $a}
    command -v $cc >/dev/null || continue
    [ $impl = avx2 ] && [ "${a:-$(uname -m)}" != x86_64 ] && continue
    for opt in -O2 -O3 -Os; do
      $cc $arch $opt -w $D -DSAMPLER="\"$S/src/sampler.c\"" -I"$S/include" -S "$HERE/ct_cdt.c" -o "$T/f.s" 2>/dev/null || continue
      python3 - "$T/f.s" "$impl $cc $arch $opt" <<'EOF' || status=1
import re, sys
lines = open(sys.argv[1]).read().splitlines()
# bodies of cdt_lookup and (if not inlined) sample_gauss83
body, on = [], False
for l in lines:
    m = re.match(r"^([A-Za-z_.]\w*):", l)
    if m:
        if not re.match(r"\.?L", m.group(1)):  # local labels stay in the function
            on = m.group(1).lstrip("_") in ("cdt_lookup", "sample_gauss83")
        continue
    if on and l.strip() and not re.match(r"\s*[.#;]|\s*//", l):
        body.append(re.sub(r"\s*(##|\s#\s|;|//).*", "", l).strip())
cond = re.compile(r"^(j(?!mp)[a-z]+|b\.[a-z]+|cbn?z|tbn?z)\b")
counter = re.compile(r"^(cmp[lq]?\s+\$\d+,\s*%\w+|cmp\s+[xw]\d+,\s*#\d+|subs\s+[xw]\d+,\s*[xw]\d+,\s*#\d+|"
                     r"(add|sub|inc|dec)[lq]?\s+(\$-?\d+,\s*)?%\w+)$")
n = bad = 0
for i, l in enumerate(body):
    if cond.match(l):
        n += 1
        if not (i and counter.match(body[i - 1])):
            bad += 1
            print("   not a loop counter:", body[i - 1] if i else "", "|", l)
print(f"{sys.argv[2]}: {n} conditional branches, {bad} not on a loop counter")
sys.exit(bad != 0)
EOF
    done
  done
done

if command -v valgrind >/dev/null && [ -r /usr/include/valgrind/memcheck.h ]; then
  AVX2=1; grep -qw avx2 /proc/cpuinfo 2>/dev/null || { AVX2=""; echo "valgrind: avx2 and -march=haswell builds skipped (no AVX2 support on this CPU)"; }
  for impl in ref avx2; do
    [ -z "$AVX2" ] && [ $impl = avx2 ] && continue
    S="$ROOT/$impl"
    if [ $impl = ref ]; then D="-DHAETAE_CONFIG_MODE=HAETAE_MODE2"; SRC=$(ls "$S"/src/*.c | grep -v '/sampler.c$')
    else D="-DHAETAE_MODE=2 -mavx2 -maes"; SRC=$(ls "$S"/src/*.c "$S"/src/*.S | grep -v '/sampler.c$'); fi
    for cc in gcc clang; do
      command -v $cc >/dev/null || continue
      # -march=haswell: vectorized with AVX2 only; -march=native: all extensions of this CPU
      for opt in "-O2" "-O3" "-Os" "-O3 -march=haswell" "-O3 -march=native"; do
        [ -z "$AVX2" ] && [ "$opt" = "-O3 -march=haswell" ] && continue
        $cc $opt -g -w $D -DCT_VALGRIND -DSAMPLER="\"$S/src/sampler.c\"" -I"$S/include" $SRC "$HERE/ct_cdt.c" -o "$T/v" || { dyn=1; continue; }
        dyn=${dyn:-0}
        if valgrind -q --error-exitcode=9 "$T/v" >"$T/v.out" 2>&1; then echo "valgrind $impl $cc $opt: no secret-dependent branch or index"
        else echo "valgrind $impl $cc $opt: REPORTED"; head -12 "$T/v.out"; dyn=1; fi
      done
    done
  done
else
  echo "valgrind not available: dynamic check skipped (Linux: sudo apt install -y valgrind)"
fi
rm -rf "$T"
exit ${dyn:-$status}
