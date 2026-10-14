#!/bin/bash
# Checks that the benchmark core really runs at its base frequency: the
# time-stamp counter always ticks at the nominal rate, so cycle counts are
# inflated if the core is clamped (power saving, weak charger, thermal limit).
# Prints the frequency settings, the power supply state, and the frequency
# measured under load (perf cycles per second, and turbostat if available).
# usage: tools/perf/sysinfo.sh        Environment: CORE (default 2), OUT.
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
. "$ROOT/tools/perf/common.sh"
CPU=/sys/devices/system/cpu
mkdir -p "$ROOT/results"
OUT=${OUT:-$ROOT/results/sysinfo-$(date +%Y%m%d-%H%M%S).txt}
show() { for f in "$@"; do [ -r "$f" ] && echo "$f: $(cat "$f" 2>/dev/null | tr '\n' ' ')"; done; }
{
  echo "# $(date)"
  echo "# cpu:$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-); kernel $(uname -r); core $CORE"
  echo "== settings"
  show $CPU/intel_pstate/status $CPU/intel_pstate/no_turbo $CPU/intel_pstate/max_perf_pct \
    $CPU/intel_pstate/min_perf_pct $CPU/smt/control
  show $CPU/cpu$CORE/cpufreq/scaling_governor $CPU/cpu$CORE/cpufreq/energy_performance_preference \
    $CPU/cpu$CORE/cpufreq/scaling_min_freq $CPU/cpu$CORE/cpufreq/scaling_max_freq \
    $CPU/cpu$CORE/cpufreq/cpuinfo_min_freq $CPU/cpu$CORE/cpufreq/cpuinfo_max_freq \
    $CPU/cpu$CORE/cpufreq/base_frequency
  command -v powerprofilesctl >/dev/null && echo "power profile: $(powerprofilesctl get 2>/dev/null)"
  echo "== power supply"
  for d in /sys/class/power_supply/*; do
    echo "$(basename "$d"): $(for a in type online status capacity; do [ -r "$d/$a" ] && printf '%s=%s ' $a "$(cat "$d/$a")"; done)"
  done
  echo "== thermal"
  show $CPU/cpu$CORE/thermal_throttle/core_throttle_count $CPU/cpu$CORE/thermal_throttle/package_throttle_count
  for z in /sys/class/thermal/thermal_zone*; do
    [ -r "$z/temp" ] && echo "$(cat "$z/type" 2>/dev/null): $(($(cat "$z/temp") / 1000)) C"
  done
  echo "== frequency under load (busy loop on core $CORE)"
  # detached from the output pipe, and stopped also if this script is interrupted
  taskset -c "$CORE" sh -c 'while :; do :; done' >/dev/null 2>&1 &
  BUSY=$!
  trap 'kill $BUSY 2>/dev/null' EXIT INT TERM
  sleep 2
  echo "scaling_cur_freq: $(cat $CPU/cpu$CORE/cpufreq/scaling_cur_freq 2>/dev/null) kHz"
  if command -v perf >/dev/null; then
    sudo sysctl -q kernel.perf_event_paranoid=1
    # cycles counted on the core during 3 seconds = effective frequency
    # (on hybrid CPUs perf also prints a warning for the PMU that does not cover this core)
    c=$(sudo perf stat -x, -e cycles -C "$CORE" -- sleep 3 2>&1 | grep -E '^[0-9]+,' | head -1 | cut -d, -f1)
    case "$c" in ''|*[!0-9]*) echo "perf: no cycle count" ;; *) echo "perf: $((c / 3000000)) MHz effective ($c cycles in 3 s)" ;; esac
  fi
  if command -v turbostat >/dev/null; then
    sudo modprobe msr 2>/dev/null
    sudo turbostat --quiet --cpu "$CORE" --show CPU,Busy%,Bzy_MHz,TSC_MHz,CoreTmp,PkgWatt -i 2 -n 2 2>&1 | head -8
  fi
  kill $BUSY 2>/dev/null
} 2>&1 | tee "$OUT"
echo "saved: $OUT"
