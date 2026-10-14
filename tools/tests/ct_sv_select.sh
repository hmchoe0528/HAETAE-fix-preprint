#!/bin/bash
# Counts conditional branches in the compiled SV selection loop (ct_sv_select.c,
# a copy of the loop of polyvecmk_sk_singular_value). Expected: 0 at -O2/-O3;
# at -Os only the loop-counter branch.
HERE=$(cd "$(dirname "$0")" && pwd)
for arch in x86_64 arm64; do for opt in O2 O3 Os; do for tau in 58 80 128; do
  s=$(clang -arch $arch -$opt -DTAU=$tau -S "$HERE/ct_sv_select.c" -o - 2>/dev/null)
  if [ $arch = x86_64 ]; then br=$(grep -cE "^\s+j[a-z]+\s" <<<"$s"); else br=$(grep -cE "^\s+(b\.[a-z]+|cbn?z|tbn?z)\s" <<<"$s"); fi
  echo "$arch -$opt TAU=$tau: conditional branches = $br"
done; done; done
