// Peak stack usage of key generation, signing and verification, by stack
// painting: each call runs in a thread whose stack is a buffer we own; the part
// of it below the caller is filled with a pattern before the call and scanned
// for the lowest overwritten byte after it. The implementations do not allocate
// on the heap. Built by tools/perf/stack.sh.
#ifdef AVX
#include "sign.h"
#else
#include "api.h"
#endif
#include "params.h"
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef NOCTX
#define SIGN(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, sk)
#define VERIFY(sig, siglen, m, mlen, pk) crypto_sign_verify(sig, siglen, m, mlen, pk)
#else
#define SIGN(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, NULL, 0, sk)
#define VERIFY(sig, siglen, m, mlen, pk) crypto_sign_verify(sig, siglen, m, mlen, NULL, 0, pk)
#endif

// as tools/perf/bench.c
#ifndef KEYS
#define KEYS 100
#endif
#ifndef SIGS
#define SIGS 100
#endif
#ifndef KGEN // key generations (the first KEYS keys are also used for signing)
#define KGEN 20000
#endif
#define STACK (1u << 20)
#define MARGIN 4096 // left unpainted below the caller (frame of paint())
#define PAT 0xA5

static uint8_t *stk;
static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES], sig[CRYPTO_BYTES], m[32] = {1};
static size_t siglen;
static size_t peak[3];
static int bad;

static __attribute__((noinline)) void paint(uint8_t *top) {
  for (volatile uint64_t *p = (volatile uint64_t *)stk; (uint8_t *)p < top; p++)
    *p = PAT * 0x0101010101010101ull;
}
// bytes used below the caller's frame by the call
static size_t used(const uint8_t *top) {
  const uint8_t *p = stk;
  while (p < top && *p == PAT)
    p++;
  if (p == stk)
    bad = 2; // the whole painted region was used: increase STACK
  return (size_t)(top + MARGIN - p);
}
static void upd(int i, size_t u) {
  if (u > peak[i])
    peak[i] = u;
}

static void *run(void *arg) {
  volatile uint8_t here;
  uint8_t *top = (uint8_t *)&here - MARGIN;
  (void)arg;
  for (int k = 0; k < KGEN; k++) {
    paint(top);
    crypto_sign_keypair(pk, sk);
    upd(0, used(top));
    for (int s = 0; k < KEYS && s < SIGS; s++) {
      m[1] = (uint8_t)s;
      m[2] = (uint8_t)k;
      paint(top);
      SIGN(sig, &siglen, m, sizeof m, sk);
      upd(1, used(top));
      paint(top);
      bad |= VERIFY(sig, siglen, m, sizeof m, pk) != 0;
      upd(2, used(top));
    }
  }
  return NULL;
}

int main(void) {
  pthread_t t;
  pthread_attr_t a;
  if (posix_memalign((void **)&stk, 1u << 16, STACK) || pthread_attr_init(&a) ||
      pthread_attr_setstack(&a, stk, STACK) || pthread_create(&t, &a, run, NULL) || pthread_join(t, NULL)) {
    puts("THREAD FAIL");
    return 1;
  }
  if (bad) {
    puts(bad & 2 ? "STACK TOO SMALL" : "VERIFY FAIL");
    return 1;
  }
  printf("keygen %zu  sign %zu  verify %zu  bytes (peak stack; %d key generations, %d signatures)\n", peak[0], peak[1],
         peak[2], KGEN, KEYS * SIGS);
  return 0;
}
