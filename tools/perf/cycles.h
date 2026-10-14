// Cycle counter for the benchmarks. Include before the HAETAE headers.
// Linux: core cycles from the performance counter (user mode), which do not
// depend on the frequency the core runs at. The time-stamp counter ticks at
// the nominal rate instead, and over-counts when the core is clamped below it
// (e.g. 900 MHz base frequency with Turbo Boost off, TSC at 2419 MHz).
// Fallback: TSC on x86, nanoseconds elsewhere.
#ifndef CYCLES_H
#define CYCLES_H
#include <stdint.h>
#include <string.h>
#include <time.h>

#if defined(__linux__)
#include <linux/perf_event.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif
#if defined(__x86_64__)
#include <x86intrin.h>
#endif

static int cycles_fd = -1;

// returns the name of the unit in use
static const char *cycles_init(void) {
#if defined(__linux__)
  struct perf_event_attr a;
  memset(&a, 0, sizeof a);
  a.type = PERF_TYPE_HARDWARE;
  a.size = sizeof a;
  a.config = PERF_COUNT_HW_CPU_CYCLES;
  a.exclude_kernel = 1;
  a.exclude_hv = 1;
  cycles_fd = (int)syscall(SYS_perf_event_open, &a, 0, -1, -1, 0);
  if (cycles_fd >= 0)
    return "cycles";
#endif
#if defined(__x86_64__)
  return "TSC ticks";
#else
  return "ns";
#endif
}

static inline uint64_t now(void) {
#if defined(__linux__)
  uint64_t v;
  if (cycles_fd >= 0 && read(cycles_fd, &v, sizeof v) == (long)sizeof v)
    return v;
#endif
#if defined(__x86_64__)
  _mm_lfence();
  return __rdtsc();
#else
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (uint64_t)t.tv_sec * 1000000000u + (uint64_t)t.tv_nsec;
#endif
}
#endif
