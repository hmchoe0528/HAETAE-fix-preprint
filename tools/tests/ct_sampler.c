// Constant-time check of the secret-dependent computations with valgrind
// (tools/tests/ct_sampler.sh): the inputs are marked undefined, so that any
// branch or memory index depending on them is reported. The outputs are
// declassified afterwards; the accept/reject decisions taken on them are
// public by design.
//   -DCT_SCALAR  -DSAMPLER="<tree>/src/sampler.c"     base sampler (CDT, square, exponential,
//                                                      acceptance bit), inverse square root,
//                                                      scaling, key-generation singular value
//   -DCT_VECTOR  -DSAMPLERX4="<avx2>/src/samplerx4.c"  AVX2 sampler steps 0-4
//   -DCT_SCALING -DPOLYFIX="<avx2>/src/polyfix.c"      AVX2 scaling
// Without -DCT_VALGRIND the marks are no-ops (build and run test only).
#ifdef CT_VALGRIND
#include <valgrind/memcheck.h>
#define SECRET(p, n) VALGRIND_MAKE_MEM_UNDEFINED(p, n)
#define PUBLIC(p, n) VALGRIND_MAKE_MEM_DEFINED(p, n)
#else
#define SECRET(p, n) ((void)(p))
#define PUBLIC(p, n) ((void)(p))
#endif
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static uint64_t st = 0x9E3779B97F4A7C15ULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
static void fill(void *p, size_t n) { uint8_t *b = p; for (size_t i = 0; i < n; i++) b[i] = (uint8_t)xr(); }

#if defined(CT_SCALAR)
#include SAMPLER
#include "fixpoint.h"
#include "polyvec.h"
#ifdef AVX
#define SINGULAR_VALUE polyvecmk_sqsing_value
#else
#define SINGULAR_VALUE polyvecmk_sk_singular_value
#endif
int main(void) {
  uint64_t acc = 0;
  for (int it = 0; it < 300; it++) {
    uint8_t rnd[GAUSS_RAND_BYTES];
    fp96_76 r, sqr;
    fill(rnd, sizeof rnd);
    if (it % 3 == 0) memset(rnd + 8, 0xff, 3); // upper CDT bits all ones
    SECRET(rnd, sizeof rnd);
    int acc_bit = sample_gauss_sigma76(&r, &sqr, rnd);
    PUBLIC(&acc_bit, sizeof acc_bit); PUBLIC(&r, sizeof r); PUBLIC(&sqr, sizeof sqr);
    acc += (uint64_t)acc_bit + r.limb48[0];
  }
  for (int it = 0; it < 300; it++) { // inverse square root and scaling
    fp96_76 x, w, y;
    x.limb48[0] = xr() & ((1ULL << 48) - 1);
    x.limb48[1] = (1ULL << 38) + (xr() & ((1ULL << 38) - 1)); // ||g||^2, about d + 2
    y.limb48[0] = xr() & ((1ULL << 48) - 1);
    y.limb48[1] = xr() & ((1ULL << 31) - 1);
    uint8_t sign = (uint8_t)(xr() & 1);
    SECRET(&x, sizeof x); SECRET(&y, sizeof y); SECRET(&sign, 1);
    fixpoint_newton_invsqrt_scaled(&w, &x);
    int32_t c = fixpoint_mul_rnd13(&y, &w, sign);
    PUBLIC(&w, sizeof w); PUBLIC(&c, sizeof c);
    acc += w.limb48[0] + (uint64_t)c;
  }
  for (int it = 0; it < 20; it++) { // singular value of the secret key
    static polyvecm s1;
    static polyveck s2;
    for (size_t i = 0; i < sizeof s1 / sizeof(int32_t); i++) ((int32_t *)&s1)[i] = (int32_t)(xr() % 3) - 1;
    for (size_t i = 0; i < sizeof s2 / sizeof(int32_t); i++) ((int32_t *)&s2)[i] = (int32_t)(xr() % 3) - 1;
    SECRET(&s1, sizeof s1); SECRET(&s2, sizeof s2);
    int64_t sv = SINGULAR_VALUE(&s1, &s2);
    PUBLIC(&sv, sizeof sv);
    acc += (uint64_t)sv;
  }
  printf("scalar: done (%llu)\n", (unsigned long long)acc);
  return 0;
}

#elif defined(CT_VECTOR)
#include SAMPLERX4
int main(void) {
  static ALIGNED_UINT8(POLY_HYPERBALL_NBLOCKS_4X * STREAM256_BLOCKBYTES * 4) outbuf;
  static ALIGNED_INT64(NUM_GAUSSIANS * 4) sc, ex, rej, cdt_hi, y_lo, y_hi;
  static ALIGNED_INT64(NUM_GAUSSIANS * 8) sqr;
  uint64_t acc = 0;
  for (int it = 0; it < 20; it++) {
    fill(outbuf.coeffs, sizeof outbuf);
    SECRET(outbuf.coeffs, sizeof outbuf);
    preprocessing_x4(sc.vec, cdt_hi.vec, sqr.vec, rej.vec, &outbuf.vec[4]);
    sample_gauss83_x4(sc.vec, cdt_hi.vec);
    sample_candidates_x4(sc.vec, sqr.vec, ex.vec, y_lo.vec, y_hi.vec);
    approx_exp_4x(ex.vec);
    rej_msk_4x(rej.vec, ex.vec, sc.vec);
    // the acceptance masks and the candidates are public from here on
    PUBLIC(&rej, sizeof rej); PUBLIC(&sc, sizeof sc); PUBLIC(&sqr, sizeof sqr);
    PUBLIC(&y_lo, sizeof y_lo); PUBLIC(&y_hi, sizeof y_hi);
    acc += (uint64_t)rej.coeffs[0] + (uint64_t)y_lo.coeffs[1];
  }
  printf("vector: done (%llu)\n", (unsigned long long)acc);
  return 0;
}

#elif defined(CT_SCALING)
#include POLYFIX
int main(void) {
  static fp96_76 samples[N];
  static uint8_t signs[N / 8];
  static polyfix y;
  uint64_t acc = 0;
  for (int it = 0; it < 50; it++) {
    fp96_76 s;
    for (int i = 0; i < N; i++) {
      samples[i].limb48[0] = xr() & ((1ULL << 48) - 1);
      samples[i].limb48[1] = xr() % (167ULL << 24); // x1 < 167 * 2^24
    }
    fill(signs, sizeof signs);
    s.limb48[0] = xr() & ((1ULL << 48) - 1);
    s.limb48[1] = xr() & ((1ULL << 28) - 1);
    SECRET(samples, sizeof samples); SECRET(signs, sizeof signs); SECRET(&s, sizeof s);
    mul_rnd13_avx(&y, samples, signs, &s);
    PUBLIC(&y, sizeof y);
    acc += (uint64_t)y.coeffs[0];
  }
  printf("scaling: done (%llu)\n", (unsigned long long)acc);
  return 0;
}
#endif
