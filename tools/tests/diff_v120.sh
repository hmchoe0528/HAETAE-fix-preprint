#!/bin/bash
# Compares the reference implementation with another source tree (e.g. the
# public v1.2.0, or a revision of this repository) on deterministic inputs:
# keys from NK seeds, and NS signatures under each of the first NKS keys
# (tools/tests/det_hash.c).
# usage: tools/tests/diff_v120.sh <other ref dir> [NK=200000] [NKS=2000] [NS=50]
set -e
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
OTHER=$1; NK=${2:-200000}; NKS=${3:-2000}; NS=${4:-50}
[ -d "$OTHER/src" ] || { echo "usage: $0 <other ref dir> [NK] [NKS] [NS]"; exit 1; }
T=$(mktemp -d)
for m in 2 3 5; do
  ${CC:-cc} -O3 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$ROOT/ref/include" "$ROOT"/ref/src/*.c "$ROOT/tools/tests/det_hash.c" -o "$T/a$m"
  ${CC:-cc} -O3 -w -DHAETAE_CONFIG_MODE=HAETAE_MODE$m -I"$OTHER/include" "$OTHER"/src/*.c "$ROOT/tools/tests/det_hash.c" -o "$T/b$m"
  ("$T/a$m" $NK $NKS $NS >"$T/a$m.txt") &
  ("$T/b$m" $NK $NKS $NS >"$T/b$m.txt") &
done
wait
for m in 2 3 5; do
  # signatures are compared only under keys that are equal
  python3 - "$T/a$m.txt" "$T/b$m.txt" $m <<'PY'
import sys
a = [l.split() for l in open(sys.argv[1])]
b = [l.split() for l in open(sys.argv[2])]
ka = {l[1]: l[2:] for l in a if l[0] == "key"}; kb = {l[1]: l[2:] for l in b if l[0] == "key"}
dk = {k for k in ka if ka[k] != kb[k]}
sa = {(l[1], l[2]): l[3:] for l in a if l[0] == "sig"}; sb = {(l[1], l[2]): l[3:] for l in b if l[0] == "sig"}
same_key = [k for k in sa if k[0] not in dk]
ds = sum(sa[k] != sb[k] for k in same_key)
print(f"mode{sys.argv[3]}: {len(dk)} of {len(ka)} keys differ; {ds} of {len(same_key)} signatures under equal keys differ")
PY
done
rm -rf "$T"
