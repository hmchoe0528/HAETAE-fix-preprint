// Cycle counts of key generation, signing and verification (tools/perf/cycles.h:
// core cycles from the performance counter on Linux). Built by tools/perf/bench.sh.
#include "cycles.h"
#ifdef AVX
#include "sign.h"
#else
#include "api.h"
#endif
#include "params.h"
#include <stdio.h>
#include <stdlib.h>

// -DNOCTX: API without context string (AVX2 release of 2024-07-04)
#ifdef NOCTX
#define SIGN(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, sk)
#define VERIFY(sig, siglen, m, mlen, pk) crypto_sign_verify(sig, siglen, m, mlen, pk)
#else
#define SIGN(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, NULL, 0, sk)
#define VERIFY(sig, siglen, m, mlen, pk) crypto_sign_verify(sig, siglen, m, mlen, NULL, 0, pk)
#endif

#ifndef KEYS
#define KEYS 100
#endif
#ifndef SIGS
#define SIGS 100
#endif
#ifndef KGEN // key generations (the first KEYS keys are also used for signing)
#define KGEN 1000
#endif

static int cmp(const void *a, const void *b) {
  uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
  return x < y ? -1 : x > y;
}
static double mean(const uint64_t *t, size_t n) {
  double s = 0;
  for (size_t i = 0; i < n; i++)
    s += (double)t[i];
  return s / (double)n;
}

int main(void) {
  static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES],
      sig[CRYPTO_BYTES], m[32] = {1};
  static uint64_t tk[KGEN], ts[KEYS * SIGS], tv[KEYS * SIGS];
  size_t siglen;
  uint64_t t;
  const char *unit = cycles_init();

  for (int k = 0; k < KGEN; k++) {
    t = now();
    crypto_sign_keypair(pk, sk);
    tk[k] = now() - t;
    for (int s = 0; k < KEYS && s < SIGS; s++) {
      m[1] = (uint8_t)s;
      m[2] = (uint8_t)k;
      t = now();
      SIGN(sig, &siglen, m, sizeof m, sk);
      ts[k * SIGS + s] = now() - t;
      t = now();
      int bad = VERIFY(sig, siglen, m, sizeof m, pk);
      tv[k * SIGS + s] = now() - t;
      if (bad) {
        puts("VERIFY FAIL");
        return 1;
      }
    }
  }
  double mk = mean(tk, KGEN), ms = mean(ts, KEYS * SIGS), mv = mean(tv, KEYS * SIGS);
  qsort(tk, KGEN, sizeof tk[0], cmp);
  qsort(ts, KEYS * SIGS, sizeof ts[0], cmp);
  qsort(tv, KEYS * SIGS, sizeof tv[0], cmp);
  // median and mean (signing has a long tail from the rejection loop);
  // the quartiles of verification, whose running time hardly depends on the
  // input, show the measurement noise
  printf("keygen %llu %.0f  sign %llu %.0f  verify %llu %.0f  %s"
         " (median mean; %d keys, %d signatures; verify q1/q3 %llu/%llu)\n",
         (unsigned long long)tk[KGEN / 2], mk,
         (unsigned long long)ts[KEYS * SIGS / 2], ms,
         (unsigned long long)tv[KEYS * SIGS / 2], mv, unit, KGEN, KEYS * SIGS,
         (unsigned long long)tv[KEYS * SIGS / 4],
         (unsigned long long)tv[3 * (KEYS * SIGS / 4)]);
  return 0;
}
