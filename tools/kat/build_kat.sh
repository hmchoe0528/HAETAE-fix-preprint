#!/bin/bash
# Build the KAT generators of a HAETAE tree.
# Linux: the tree's own kat/rng.c (NIST DRBG on OpenSSL; needs libssl-dev).
# macOS: the CommonCrypto DRBG shim of this directory (same output, no OpenSSL).
# usage: build_kat.sh <tree> <outdir> [ref|avx2]
#   KAT_SRC: directory with kat_sign.c, PQCgenKAT_sign.c, rng.c (default: <tree>/kat)
set -e
T=$1; O=$2; KIND=${3:-ref}
HERE=$(cd "$(dirname "$0")" && pwd)
K=${KAT_SRC:-$T/kat}
mkdir -p "$O"
if [ "$(uname)" = Darwin ]; then
  CC=${CC:-clang}; RNG="$HERE/rng_commoncrypto.c"; INC="-I$K -I$HERE"; LIBS=""
  [ "$KIND" = avx2 ] && ARCH="-arch x86_64 -march=haswell -maes" || ARCH=""
else
  CC=${CC:-gcc}; RNG="$K/rng.c"; INC="-I$K"; LIBS="-lcrypto"
  [ "$KIND" = avx2 ] && ARCH="-mavx2 -maes -march=native" || ARCH=""
fi
if [ "$KIND" = avx2 ]; then SRCS="$(ls "$T"/src/*.c "$T"/src/*.S | grep -v randombytes.c)"
else SRCS="$(ls "$T"/src/*.c | grep -v randombytes.c)"; fi
for m in 2 3 5; do
  $CC $ARCH -O2 -w -DHAETAE_MODE=$m -DHAETAE_CONFIG_MODE=HAETAE_MODE$m \
    -I"$T/include" $INC $SRCS "$K/kat_sign.c" "$K/PQCgenKAT_sign.c" "$RNG" $LIBS -o "$O/kat$m"
done
