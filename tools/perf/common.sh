# Sourced by the scripts of tools/perf: the benchmark core and the baselines.

# A core for the benchmark: online, not CPU 0, and a performance core on hybrid
# CPUs (/sys/devices/cpu_core/cpus lists them). Run after "bench.sh setup",
# which takes the SMT siblings offline.
pick_core() {
  local cpu=/sys/devices/system/cpu list c picked=""
  if [ -r /sys/devices/cpu_core/cpus ]; then list=$(cat /sys/devices/cpu_core/cpus)
  elif [ -r $cpu/online ]; then list=$(cat $cpu/online)
  else echo 2; return; fi
  for part in $(echo "$list" | tr ',' ' '); do
    for c in $(seq "${part%-*}" "${part#*-}"); do
      [ "$c" = 0 ] && continue
      [ -r $cpu/cpu$c/online ] && [ "$(cat $cpu/cpu$c/online)" != 1 ] && continue
      picked="$picked $c"
    done
  done
  set -- $picked
  echo "${2:-${1:-0}}" # the second such core if there is one
}
CORE_USER=${CORE:-}
CORE=${CORE:-$(pick_core)}

# The baselines: the public reference v1.1.2 and the AVX2 release of 2024-07-04.
BASE_REF=baselines/haetae-1.1.2-ref
BASE_AVX2=baselines/haetae-avx2-2024-07-04

# copy_tree <tree> <dir>: copies a tree to <dir>/ref or <dir>/avx2 and prints the
# implementations it copied. <tree> is "current" (ref/ and avx2/ of this
# repository), "avx2-aligned" (the AVX2 release with tools/perf/avx2-aligned.diff,
# i.e. with the interface of v1.1.2), or a directory such as baselines/haetae-1.2.0-ref.
copy_tree() {
  case $1 in
    current) cp -R "$ROOT/ref" "$ROOT/avx2" "$2/"; echo ref avx2 ;;
    avx2-aligned) cp -R "$ROOT/$BASE_AVX2" "$2/avx2" && patch -s -p1 -d "$2" <"$ROOT/tools/perf/avx2-aligned.diff"; echo avx2 ;;
    *) if [ -e "$ROOT/$1/src/samplerx4.c" ]; then cp -R "$ROOT/$1" "$2/avx2"; echo avx2
       else cp -R "$ROOT/$1" "$2/ref"; echo ref; fi ;;
  esac
}
