#!/bin/bash
# Known-answer tests: generates the 100 vectors per parameter set with the
# reference implementation, the AVX2 implementation (x86_64) and the public
# v1.2.0 reference code (baselines/), and compares the SHA-256 of the .rsp
# files with each other and with tools/kat/expected-sha256.txt.
# usage: tools/kat/check_kat.sh
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
T=$(mktemp -d)
status=0
sha() { if command -v sha256sum >/dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
gen() { # name, tree, kind, [kat source dir]
  local name=$1 tree=$2 kind=$3
  if ! KAT_SRC=${4:-$tree/kat} "$ROOT/tools/kat/build_kat.sh" "$tree" "$T/$name" "$kind" 2>"$T/$name.err"; then
    echo "$name: BUILD FAILED"; head -5 "$T/$name.err"; status=1; return
  fi
  (cd "$T/$name" && for m in 2 3 5; do ./kat$m >/dev/null; done && sha PQCsignKAT_haetae_mode*.rsp >"$T/$name.sha")
  echo "== $name"; cat "$T/$name.sha"
  if diff -q "$T/$name.sha" "$ROOT/tools/kat/expected-sha256.txt" >/dev/null; then echo "$name: equal to the expected hashes"
  else echo "$name: DIFFERENT from the expected hashes"; status=1; fi
}
gen ref "$ROOT/ref" ref
if [ "$(uname)" = Darwin ] || grep -qw avx2 /proc/cpuinfo 2>/dev/null; then gen avx2 "$ROOT/avx2" avx2
else echo "== avx2"; echo "avx2: skipped (no AVX2 support on this CPU)"; fi
[ -d "$ROOT/baselines/haetae-1.2.0-ref/src" ] && gen v1.2.0-ref "$ROOT/baselines/haetae-1.2.0-ref" ref "$ROOT/ref/kat"
rm -rf "$T"
exit $status
