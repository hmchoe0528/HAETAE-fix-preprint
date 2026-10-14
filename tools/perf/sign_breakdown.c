// Where the signing time goes. Per signature (means): cycles of signing, of
// the hyperball sampler inside it, of the Gaussian sampling inside that, and of
// the randomness (SHAKE256) the Gaussian sampling draws; then the cost of the
// CDT lookup measured alone, and the resulting split
//   randomness | CDT lookup | rest of the Gaussian sampler | scalar sampling
//   (AVX2 trees only) | scaling | rest.
// The CDT lookup is too short to be timed inside signing: its share is the
// number of lookups made during signing times the cost of one lookup measured
// alone. Reference trees: one lookup per trial of the base sampler (counted at
// its call of fixpoint_square). AVX2 trees: one CDT step (NUM_GAUSSIANS vectors
// of four) per call of sample_gauss_N_4x; the sampling done by scalar code
// (sample_gauss completing the vectors, sample_gauss_N for the polynomials
// that polyfix.c draws without the vector sampler) is timed as a whole and
// reported as its own component, with its randomness and lookups inside.
//
// The tree's own sampler, polyfix.c and sign.c are compiled as part of this
// file (-DSAMPLER, -DPOLYFIX, -DSIGN give their paths) with timers around the
// calls named above; nothing else changes. Built by
// tools/perf/bench_components.sh; -DAVX for the AVX2 trees, -DCDT16 for the
// trees with the 16-bit CDT, -DNOCTX for the API without context string (AVX2
// release of 2024-07-04).
#include "cycles.h"
#ifdef AVX
#include "sign.h"
#include "fips202x4.h"
#else
#include "api.h"
#endif
#include "fips202.h"
#include "params.h"
#include "polyfix.h"
#include "sampler.h"
#include "symmetric.h"
#include <stdio.h>
#include <stdlib.h>

static uint64_t t_rand, t_gauss, t_scalar, t_scalar_N, t_hyper, n_cdt, n_hyper, t0_rand, t0_scalar, t0_gauss, t0_hyper;
static uint16_t ret_hyper;
static int ret_scalar;
#define TIMED(acc, t0, call) (t0 = now(), call, acc += now() - t0)

// randomness drawn by the sampler
#ifdef AVX
#undef shake256x4_absorb_once
#undef shake256x4_squeezeblocks_vec
#undef shake256x4_squeezeblocks
#define shake256x4_absorb_once(...) TIMED(t_rand, t0_rand, FIPS202X4_NAMESPACE(shake256x4_absorb_once)(__VA_ARGS__))
#define shake256x4_squeezeblocks_vec(...) \
  TIMED(t_rand, t0_rand, FIPS202X4_NAMESPACE(shake256x4_squeezeblocks_vec)(__VA_ARGS__))
#define shake256x4_squeezeblocks(...) TIMED(t_rand, t0_rand, FIPS202X4_NAMESPACE(shake256x4_squeezeblocks)(__VA_ARGS__))
static __typeof__(sample_gauss) *const scalar_sample_gauss = sample_gauss; // with or without name prefix
#undef sample_gauss
#define sample_gauss(...) \
  (t0_scalar = now(), ret_scalar = (int)scalar_sample_gauss(__VA_ARGS__), t_scalar += now() - t0_scalar, ret_scalar)
#else
#undef stream256_init
#undef stream256_squeezeblocks
#define stream256_init(...) TIMED(t_rand, t0_rand, shake256_stream_init(__VA_ARGS__))
#define stream256_squeezeblocks(...) TIMED(t_rand, t0_rand, shake256_squeezeblocks(__VA_ARGS__))
#undef fixpoint_square
#define fixpoint_square(...) (n_cdt++, HAETAE_NAMESPACE(fixpoint_square)(__VA_ARGS__))
#endif
// The compiler inlines the CDT lookup and specializes each copy, so the lookup
// measured alone is not exactly the code that runs during signing (reference
// trees: up to 20% apart). -DCDT_NOINLINE keeps one copy out of line instead,
// which in turn changes the signing code (1-5% slower). Either way the split
// between "cdt" and "sampler_rest" of the reference trees is an estimate; their
// sum, measured during signing, is not.
#ifndef CDT_NOINLINE
#elif defined(AVX) && defined(CDT16)
static void sample_gauss16_x4(__m256i *r) __attribute__((noinline));
#elif defined(AVX)
static void sample_gauss83_x4(__m256i *r, const __m256i *rhi_v) __attribute__((noinline));
#elif defined(CDT16)
static uint64_t sample_gauss16(const uint64_t rand16) __attribute__((noinline));
#else
static uint64_t sample_gauss83(const uint64_t rand_lo, const uint32_t rand_hi) __attribute__((noinline));
#endif
#include SAMPLER
#ifndef AVX
#undef fixpoint_square
#define fixpoint_square HAETAE_NAMESPACE(fixpoint_square)
#endif

// calls made by polyfix.c
#ifdef AVX
#undef sample_gauss_N
#define sample_gauss_N(...) TIMED(t_scalar_N, t0_scalar, HAETAE_NAMESPACE(sample_gauss_N)(__VA_ARGS__))
#undef sample_gauss_N_4x
#define sample_gauss_N_4x(...) (n_cdt++, TIMED(t_gauss, t0_gauss, HAETAE_NAMESPACE(sample_gauss_N_4x)(__VA_ARGS__)))
#else
#undef sample_gauss_N
#define sample_gauss_N(...) TIMED(t_gauss, t0_gauss, HAETAE_NAMESPACE(sample_gauss_N)(__VA_ARGS__))
#endif
#include POLYFIX

// call made by sign.c
#undef polyfixveclk_sample_hyperball
#define polyfixveclk_sample_hyperball(...)                                                   \
  (t0_hyper = now(), ret_hyper = HAETAE_NAMESPACE(polyfixveclk_sample_hyperball)(__VA_ARGS__), \
   t_hyper += now() - t0_hyper, n_hyper++, ret_hyper)
#include SIGN

#ifdef NOCTX
#define SIGN_CALL(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, sk)
#else
#define SIGN_CALL(sig, siglen, m, mlen, sk) crypto_sign_signature(sig, siglen, m, mlen, NULL, 0, sk)
#endif
#ifndef KEYS
#define KEYS 100
#endif
#ifndef SIGS
#define SIGS 100
#endif
#define TRIALS 4096

static uint64_t xs = 88172645463325252ULL;
static uint64_t xr(void) {
  xs ^= xs << 13, xs ^= xs >> 7, xs ^= xs << 17;
  return xs;
}

static int cmp_d(const void *a, const void *b) { return (*(const double *)a > *(const double *)b) - (*(const double *)a < *(const double *)b); }
static double median(double *v, int n) {
  qsort(v, (size_t)n, sizeof *v, cmp_d);
  return v[n / 2];
}

// the CDT lookup alone, in the unit the tree calls it: one lookup (reference),
// NUM_GAUSSIANS vectors of four (AVX2); median of BLOCKS measurements.
// Reference trees: *base is one trial of the base sampler alone (lookup included).
#define BLOCKS 201
static double cdt_alone(double *base) {
  static double v[BLOCKS];
  volatile uint64_t acc = 0;
  uint64_t t;
#ifdef AVX
  static ALIGNED_INT64(NUM_GAUSSIANS * 4) r, hi;
  for (int b = 0; b < BLOCKS; b++) {
    v[b] = 0;
    for (int rep = 0; rep < 10; rep++) {
      for (int i = 0; i < NUM_GAUSSIANS * 4; i++) {
#ifdef CDT16
        uint64_t x = xr() & 0xffff;
        r.coeffs[i] = (int64_t)((x << 32) | x); // duplicated 16-bit randomness
#else
        r.coeffs[i] = (int64_t)xr();
        hi.coeffs[i] = (int64_t)(xr() >> 45);
#endif
      }
      t = now();
#ifdef CDT16
      sample_gauss16_x4(r.vec);
#else
      sample_gauss83_x4(r.vec, hi.vec);
#endif
      v[b] += (double)(now() - t) / 10;
    }
  }
  (void)hi, (void)acc;
  *base = 0;
  return median(v, BLOCKS);
#else
  static uint8_t buf[GAUSS_RAND_BYTES * TRIALS];
  static uint64_t lo[TRIALS];
  static uint32_t hi[TRIALS];
  uint64_t r[4]; // uint64_t or fp96_76, depending on the tree
  fp96_76 sq;
  shake256(buf, sizeof buf, (const uint8_t *)"seed", 4);
  for (int i = 0; i < TRIALS; i++)
    lo[i] = xr(), hi[i] = (uint32_t)(xr() >> 45);
  for (int b = 0; b < BLOCKS; b++) {
    t = now();
    for (int i = 0; i < TRIALS; i++)
      acc += (uint64_t)sample_gauss_sigma76((void *)r, &sq, buf + GAUSS_RAND_BYTES * i);
    v[b] = (double)(now() - t) / TRIALS;
  }
  *base = median(v, BLOCKS);
  for (int b = 0; b < BLOCKS; b++) {
    t = now();
    for (int i = 0; i < TRIALS; i++)
#ifdef CDT16
      acc += sample_gauss16(lo[i] & 0xffff);
#else
      acc += sample_gauss83(lo[i], hi[i]);
#endif
    v[b] = (double)(now() - t) / TRIALS;
  }
  (void)hi;
  return median(v, BLOCKS);
#endif
}

int main(void) {
  static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES], sig[CRYPTO_BYTES], m[32] = {1};
  size_t siglen;
  uint64_t t, t_sign = 0;
  const char *unit = cycles_init();
  for (int k = 0; k < KEYS; k++) {
    crypto_sign_keypair(pk, sk);
    for (int s = 0; s < SIGS; s++) {
      m[1] = (uint8_t)s;
      m[2] = (uint8_t)k;
      t = now();
      SIGN_CALL(sig, &siglen, m, sizeof m, sk);
      t_sign += now() - t;
    }
  }
  const double n = (double)KEYS * SIGS;
  const double sign = (double)t_sign / n, hyper = (double)t_hyper / n, rnd = (double)t_rand / n;
  const uint64_t n_lookups = n_cdt; // the measurement below runs the base sampler again
  double base;
  const double lookups = (double)n_lookups / n, cdt1 = cdt_alone(&base), cdt = cdt1 * lookups;
#ifdef AVX
  // scalar code: sample_gauss inside sample_gauss_N_4x (completion of the vectors), and
  // sample_gauss_N for the polynomials that polyfix.c draws without the vector sampler
  const double sampler = (double)(t_gauss + t_scalar_N) / n, scalar = (double)(t_scalar + t_scalar_N) / n;
  printf("raw: sign %.0f hyperball %.0f gaussian %.0f randomness of the vector sampler %.0f | "
         "hyperball samples %.3f, CDT steps %.2f, one CDT step alone %.0f\n",
         sign, hyper, sampler, rnd, (double)n_hyper / n, lookups, cdt1);
#else
  const double sampler = (double)t_gauss / n, scalar = 0;
  printf("raw: sign %.0f hyperball %.0f gaussian %.0f randomness %.0f | "
         "hyperball samples %.3f, CDT lookups %.0f, one CDT lookup alone %.1f, one trial of the base sampler alone %.1f\n",
         sign, hyper, sampler, rnd, (double)n_hyper / n, lookups, cdt1, base);
#endif
  printf("split: randomness %.0f cdt %.0f sampler_rest %.0f scalar_sampling %.0f scaling %.0f rest %.0f total %.0f %s "
         "(means per signature; %d signatures)\n",
         rnd, cdt, sampler - rnd - cdt - scalar, scalar, hyper - sampler, sign - hyper, sign, unit, KEYS * SIGS);
  return 0;
}
