// Cost of the scalar Gaussian sampler, per sample: the whole
// sample_gauss_sigma76, its randomness (SHAKE256 output), and the CDT lookup.
// For the 83-bit CDT, four equivalent comparisons are timed and checked
// against each other. Built by tools/perf/bench_sampler.sh with
// -DSAMPLER="\"<path>/ref/src/sampler.c\"" (and -DORIG for the 16-bit CDT).
#include "cycles.h"
#include SAMPLER
#include "fips202.h"
#include <stdio.h>

#define N 4096
#define REP 400
static uint64_t s = 88172645463325252ULL;
static uint64_t xr(void) {
  s ^= s << 13;
  s ^= s >> 7;
  s ^= s << 17;
  return s;
}

#ifndef ORIG
typedef unsigned __int128 u128;
#define NOINL __attribute__((noinline))
// A: 128-bit subtraction for all entries
NOINL static uint64_t cdtA(uint64_t lo, uint32_t hi) {
  uint64_t c = 0;
  u128 rnd = ((u128)hi << 64) | lo;
  for (unsigned i = 0; i < CDTHILEN; i++)
    c += (uint64_t)((rnd - (((u128)CDT83_HI[i] << 64) | CDT83_LO[i])) >> 127);
  for (unsigned i = CDTHILEN; i < CDTLEN; i++)
    c += (uint64_t)((rnd - (((u128)0x7ffff << 64) | CDT83_LO[i])) >> 127);
  return CDTLEN - c;
}
// B: two 64-bit words with an explicit borrow for all entries
NOINL static uint64_t cdtB(uint64_t lo, uint32_t hi) {
  uint64_t c = 0;
  for (unsigned i = 0; i < CDTHILEN; i++) {
    uint64_t b = (CDT83_LO[i] > lo);
    c += ((uint64_t)hi - CDT83_HI[i] - b) >> 63;
  }
  for (unsigned i = CDTHILEN; i < CDTLEN; i++) {
    uint64_t b = (CDT83_LO[i] > lo);
    c += ((uint64_t)hi - 0x7ffff - b) >> 63;
  }
  return CDTLEN - c;
}
// tail entries: upper part 2^19 - 1 >= hi, so count the borrows and combine
static inline uint64_t tail(uint64_t lo, uint32_t hi) {
  uint64_t d = 0;
  for (unsigned i = CDTHILEN; i < CDTLEN; i++)
    d += (CDT83_LO[i] > lo);
  uint64_t lt = ((uint64_t)hi - 0x7ffff) >> 63;       // hi <  2^19 - 1
  uint64_t eq = (((uint64_t)hi ^ 0x7ffff) - 1) >> 63; // hi == 2^19 - 1
  return (-lt & (CDTLEN - CDTHILEN)) | (-eq & d);
}
// C: A for the first entries, borrow count for the tail
NOINL static uint64_t cdtC(uint64_t lo, uint32_t hi) {
  uint64_t c = 0;
  u128 rnd = ((u128)hi << 64) | lo;
  for (unsigned i = 0; i < CDTHILEN; i++)
    c += (uint64_t)((rnd - (((u128)CDT83_HI[i] << 64) | CDT83_LO[i])) >> 127);
  return CDTLEN - c - tail(lo, hi);
}
// D: B for the first entries, borrow count for the tail
NOINL static uint64_t cdtD(uint64_t lo, uint32_t hi) {
  uint64_t c = 0;
  for (unsigned i = 0; i < CDTHILEN; i++) {
    uint64_t b = (CDT83_LO[i] > lo);
    c += ((uint64_t)hi - CDT83_HI[i] - b) >> 63;
  }
  return CDTLEN - c - tail(lo, hi);
}
NOINL static uint64_t cdtLib(uint64_t lo, uint32_t hi) { return sample_gauss83(lo, hi); }
#endif

int main(void) {
  static uint8_t buf[GAUSS_RAND_BYTES * N];
  volatile uint64_t acc = 0;
  uint64_t t;
  const char *UNIT = cycles_init();
  shake256(buf, sizeof buf, (const uint8_t *)"seed", 4);

  // whole base sampler
  fp96_76 sq;
#ifdef ORIG
  uint64_t r;
#else
  fp96_76 r;
#endif
  t = now();
  for (int rep = 0; rep < REP; rep++)
    for (int i = 0; i < N; i++)
      acc += sample_gauss_sigma76(&r, &sq, buf + GAUSS_RAND_BYTES * i);
  double all = (double)(now() - t) / ((double)REP * N);

  // its randomness
  t = now();
  for (int rep = 0; rep < REP; rep++)
    shake256(buf, sizeof buf, buf, 32);
  double rnd = (double)(now() - t) / ((double)REP * N);
  printf("  sample_gauss_sigma76 %.1f, SHAKE256 output (%d bytes) %.1f %s per sample\n",
         all, GAUSS_RAND_BYTES, rnd, UNIT);

#ifdef ORIG
  t = now();
  for (int rep = 0; rep < REP; rep++)
    for (int i = 0; i < N; i++)
      acc += sample_gauss16(buf[2 * i] | ((uint64_t)buf[2 * i + 1] << 8));
  printf("  CDT (16 bits, %d entries) %.1f %s per sample\n", CDTLEN,
         (double)(now() - t) / ((double)REP * N), UNIT);
#else
  static uint64_t L[N];
  static uint32_t H[N];
  for (int i = 0; i < N; i++) {
    L[i] = xr();
    H[i] = (uint32_t)(xr() & 0x7ffff);
    if (i % 3 == 0) { // boundaries of the table
      unsigned k = (unsigned)(xr() % CDTLEN);
      H[i] = k < CDTHILEN ? CDT83_HI[k] : 0x7ffff;
      L[i] = CDT83_LO[k] + (xr() % 3) - 1;
      if (i % 9 == 0)
        H[i] = 0x7ffff;
    }
  }
  uint64_t (*f[5])(uint64_t, uint32_t) = {cdtLib, cdtA, cdtB, cdtC, cdtD};
  const char *name[5] = {"library", "A: 128-bit", "B: 64-bit borrow",
                         "C: 128-bit + tail count", "D: 64-bit + tail count"};
  long bad = 0;
  for (int i = 0; i < N; i++)
    for (int j = 1; j < 5; j++)
      bad += f[j](L[i], H[i]) != f[0](L[i], H[i]);
  printf("  CDT (83 bits, %d entries), mismatches against the library: %ld\n", CDTLEN, bad);
  for (int j = 0; j < 5; j++) {
    t = now();
    for (int rep = 0; rep < REP; rep++)
      for (int i = 0; i < N; i++)
        acc += f[j](L[i], H[i]);
    printf("    %-24s %.1f %s per sample\n", name[j],
           (double)(now() - t) / ((double)REP * N), UNIT);
  }
#endif
  return 0;
}
