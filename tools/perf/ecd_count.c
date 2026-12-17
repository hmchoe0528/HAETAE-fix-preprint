// Self-consistent measurement of the signing-iteration count and its two restart
// causes, for the current reference implementation.
//
// Per parameter set it reports, from ONE run:
//   n_hyper      mean hyperball samples per signature (= mean signing iterations)
//   2(B/B')^d    empirical per-iteration norm factor (iterations per pack_sig call)
//   p_ecd        encoding acceptance (successful signatures per pack_sig call)
// which satisfy the identity  n_hyper = 2(B/B')^d / p_ecd  by construction, so the
// three are measured consistently (unlike separate runs for n_hyper and p_ecd).
// The analytic norm factor is 6.000 / 4.999 / 5.996 and the proven discrete upper
// bound 6.0047 / 5.0022 / 6.0009 (Lemma 10, floored radii); compare the
// empirical 2(B/B')^d against these. It also prints the per-key spread: the key
// condition SV(s) <= gamma^2 n predicts n_hyper and p_ecd are key-independent.
//
// sign.c is NOT modified: its two restart branches are observed by wrapping the
// hyperball sampler (one call per iteration) and pack_sig (one call per iteration
// that passed the norm check; nonzero return = the encoding did not fit), exactly
// as tools/perf/sign_breakdown.c wraps functions for timing. Reference trees only.
// Built by tools/perf/bench_ecd.sh (-DSAMPLER/-DPOLYFIX/-DSIGN give the paths).
#include "api.h"
#include "fips202.h"
#include "packing.h"
#include "params.h"
#include "polyfix.h"
#include "sampler.h"
#include "symmetric.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t n_hyper, n_pack, n_ecdrej;
static uint16_t ret_hyper;
static int ret_pack;

#include SAMPLER
#include POLYFIX

// Wrap the two calls sign.c makes whose outcome drives a full iteration restart.
#undef polyfixveclk_sample_hyperball
#define polyfixveclk_sample_hyperball(...) \
  (ret_hyper = HAETAE_NAMESPACE(polyfixveclk_sample_hyperball)(__VA_ARGS__), n_hyper++, ret_hyper)
#undef pack_sig
#define pack_sig(...) \
  (ret_pack = HAETAE_NAMESPACE(pack_sig)(__VA_ARGS__), n_pack++, n_ecdrej += (ret_pack != 0), ret_pack)
#include SIGN

#ifdef NOCTX
#define SIGN_CALL(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, sk)
#else
#define SIGN_CALL(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, NULL, 0, sk)
#endif
#ifndef KEYS
#define KEYS 1000
#endif
#ifndef SIGS
#define SIGS 1000
#endif

static int cmp_d(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

int main(void) {
  static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES];
  static uint8_t sig[CRYPTO_BYTES];
  uint8_t m[32] = {1};
  size_t siglen;
  static double kh[KEYS], kp[KEYS]; // per-key n_hyper and p_ecd, for the flatness check

  for (int k = 0; k < KEYS; k++) {
    crypto_sign_keypair(pk, sk);
    uint64_t h0 = n_hyper, p0 = n_pack;
    for (int s = 0; s < SIGS; s++) {
      m[1] = (uint8_t)s;
      m[2] = (uint8_t)k;
      m[3] = (uint8_t)(k >> 8);
      SIGN_CALL(sig, &siglen, m, sizeof m, sk);
    }
    uint64_t iters = n_hyper - h0, pack_calls = n_pack - p0;
    kh[k] = (double)iters / SIGS;              // signing iterations per signature
    kp[k] = (double)SIGS / (double)pack_calls; // successes (= SIGS) over pack_sig calls
  }

  double N = (double)KEYS * SIGS;
  double nh = (double)n_hyper / N;              // overall n_hyper
  double pecd = N / (double)n_pack;             // overall encoding acceptance
  double zf = (double)n_hyper / (double)n_pack; // overall 2(B/B')^d, empirical

  double mh = 0, mp = 0;
  for (int k = 0; k < KEYS; k++) mh += kh[k], mp += kp[k];
  mh /= KEYS, mp /= KEYS;
  double sh = 0, sp = 0;
  for (int k = 0; k < KEYS; k++) sh += (kh[k] - mh) * (kh[k] - mh), sp += (kp[k] - mp) * (kp[k] - mp);
  sh = sqrt(sh / KEYS), sp = sqrt(sp / KEYS);
  qsort(kh, KEYS, sizeof *kh, cmp_d);
  qsort(kp, KEYS, sizeof *kp, cmp_d);

  printf("n_hyper %.4f  2(B/B')^d %.4f  p_ecd %.5f  (ecd rejects %llu)\n",
         nh, zf, pecd, (unsigned long long)n_ecdrej);
  printf("per-key n_hyper: mean %.4f sd %.4f min %.4f max %.4f (SE %.4f)\n",
         mh, sh, kh[0], kh[KEYS - 1], sh / sqrt((double)KEYS));
  printf("per-key p_ecd:   mean %.5f sd %.5f min %.5f max %.5f\n",
         mp, sp, kp[0], kp[KEYS - 1]);
  printf("(%d keys x %d signatures)\n", KEYS, SIGS);
  return 0;
}
