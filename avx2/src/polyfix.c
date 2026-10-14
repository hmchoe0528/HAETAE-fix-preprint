#include "polyfix.h"
#include "decompose.h"
#include "math.h"
#include "ntt.h"
#include "params.h"
#include "reduce.h"
#include "symmetric.h"
#include <stdint.h>

/*************************************************
 * Name:        polyfix_add
 *
 * Description: Add double polynomial and integer polynomial.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyfix *c: pointer to output double polynomial
 *              - const polyfix *a: pointer to first summand
 *              - const poly *b: pointer to second summand
 **************************************************/
void polyfix_add(polyfix *c, const polyfix *a, const poly *b) {
    unsigned int i;
    __m256i tmp;

    for (i = 0; i < N/8; ++i)
    {
#if LN != (1<<13)
#error "Hardcoded for LN = 1<<13"
#endif
      tmp = _mm256_slli_epi32(b->vec[i], 13);
      c->vec[i] = _mm256_add_epi32(a->vec[i], tmp);
    }
}

/*************************************************
 * Name:        polyfixfix_sub
 *
 * Description: Subtract fixed polynomial and fixed polynomial.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyfix *c: pointer to output fixed polynomial
 *              - const polyfix *a: pointer to first summand
 *              - const polyfix *b: pointer to second summand
 **************************************************/
void polyfixfix_sub(polyfix *c, const polyfix *a, const polyfix *b) {
    unsigned int i;

    for (i = 0; i < N/8; ++i)
    {
      c->vec[i] = _mm256_sub_epi32(a->vec[i], b->vec[i]);
    }
}


/*************************************************
 * Name:        polyfix_round
 *
 * Description: rounds a fixed polynomial to integer polynomial
 *
 * Arguments:   - poly *a: output integer polynomial
 *              - poly *b: input fixed polynomial
 **************************************************/
static const union {
  __m256i vec[4];
  int32_t arr[4*8];
} ln1_avx = {.arr = {
  -LN + 1, -LN + 1, -LN + 1, -LN + 1, -LN + 1, -LN + 1, -LN + 1, -LN + 1,
  LN/2, LN/2, LN/2, LN/2, LN/2, LN/2, LN/2, LN/2,
  LN-1, LN-1, LN-1, LN-1, LN-1, LN-1, LN-1, LN-1,
  0, 0, 0, 0, 0, 0, 0, 0
  }};
void polyfix_round(poly *a, const polyfix *b) {
    unsigned i;
    __m256i tmp, tmp2;

    for (i = 0; i < N/8; ++i)
    {
      tmp = _mm256_srai_epi32(b->vec[i], 31);
      tmp = _mm256_and_si256(tmp, ln1_avx.vec[0]);
      tmp = _mm256_add_epi32(b->vec[i], tmp);
      tmp = _mm256_add_epi32(tmp, ln1_avx.vec[1]);
      a->vec[i] = _mm256_srai_epi32(tmp, 13);
      tmp2 = _mm256_srli_epi32(b->vec[i], 31); // 1 if b is negative
      tmp = _mm256_and_si256(tmp, ln1_avx.vec[2]); // only the bits that we want to shift away
      tmp = _mm256_cmpeq_epi32(tmp, ln1_avx.vec[3]); // check if they are zero (in this case, we do not round); if so: result is all-ones
      tmp2 = _mm256_andnot_si256(tmp, tmp2); // if the rounded values are NOT zero and we were negative, we add 1
      a->vec[i] = _mm256_add_epi32(a->vec[i], tmp2);
#if LN != (1<<13)
#error "Hardcoded for LN = 1<<13"
#endif
    }
}

/**************************************************************/
/********* Double Vectors of polynomials of length K **********/
/**************************************************************/

/*************************************************
 * Name:        polyfixveck_add
 *
 * Description: Add vector to a vector of double polynomials of length K.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyveck *w: pointer to output vector
 *              - const polyveck *u: pointer to first summand
 *              - const polyveck *v: pointer to second summand
 **************************************************/
void polyfixveck_add(polyfixveck *w, const polyfixveck *u, const polyveck *v) {
    unsigned int i;

    for (i = 0; i < K; ++i)
        polyfix_add(&w->vec[i], &u->vec[i], &v->vec[i]);
}

/*************************************************
 * Name:        polyfixfixveck_sub
 *
 * Description: subtract vector to a vector of fixed polynomials of length k.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyveck *w: pointer to output vector
 *              - const polyfixveck *u: pointer to first summand
 *              - const polyfixveck *v: pointer to second summand
 **************************************************/
void polyfixfixveck_sub(polyfixveck *w, const polyfixveck *u,
                        const polyfixveck *v) {
    unsigned int i;

    for (i = 0; i < K; ++i)
        polyfixfix_sub(&w->vec[i], &u->vec[i], &v->vec[i]);
}

/*************************************************
 * Name:        polyfixveck_double
 *
 * Description: Double vector of polynomials of length K.
 *
 * Arguments:   - polyveck *b: pointer to output vector
 *              - polyveck *a: pointer to input vector
 **************************************************/
void polyfixveck_double(polyfixveck *b, const polyfixveck *a) {
    unsigned int i, j;

    for (i = 0; i < K; ++i)
        for (j = 0; j < N; ++j)
            b->vec[i].coeffs[j] = 2 * a->vec[i].coeffs[j];
}

/*************************************************
 * Name:        polyfixveck_round
 *
 * Description: rounds a fixed polynomial vector of length K
 *
 * Arguments:   - polyveck *a: output integer polynomial vector
 *              - polyfixveck *b: input fixed polynomial vector
 **************************************************/
void polyfixveck_round(polyveck *a, const polyfixveck *b) {
    unsigned i;

    for (i = 0; i < K; ++i)
        polyfix_round(&a->vec[i], &b->vec[i]);
}

/**************************************************************/
/********* Double Vectors of polynomials of length L **********/
/**************************************************************/

/*************************************************
 * Name:        polyfixvecl_add
 *
 * Description: Add vector to a vector of double polynomials of length L.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyvecl *w: pointer to output vector
 *              - const polyfixvecl *u: pointer to first summand
 *              - const polyvecl *v: pointer to second summand
 **************************************************/
void polyfixvecl_add(polyfixvecl *w, const polyfixvecl *u, const polyvecl *v) {
    unsigned int i;

    for (i = 0; i < L; ++i)
        polyfix_add(&w->vec[i], &u->vec[i], &v->vec[i]);
}

/*************************************************
 * Name:        polyfixfixvecl_sub
 *
 * Description: subtract vector to a vector of fixed polynomials of length l.
 *              No modular reduction is performed.
 *
 * Arguments:   - polyvecl *w: pointer to output vector
 *              - const polyfixvecl *u: pointer to first summand
 *              - const polyfixvecl *v: pointer to second summand
 **************************************************/
void polyfixfixvecl_sub(polyfixvecl *w, const polyfixvecl *u,
                        const polyfixvecl *v) {
    unsigned int i;

    for (i = 0; i < L; ++i)
        polyfixfix_sub(&w->vec[i], &u->vec[i], &v->vec[i]);
}
/*************************************************
 * Name:        polyfixvecl_double
 *
 * Description: Double vector of polynomials of length L.
 *
 * Arguments:   - polyveck *b: pointer to output vector
 *              - polyveck *a: pointer to input vector
 **************************************************/
void polyfixvecl_double(polyfixvecl *b, const polyfixvecl *a) {
    unsigned int i, j;

    for (i = 0; i < L; ++i)
        for (j = 0; j < N/8; ++j) {
            b->vec[i].vec[j] = _mm256_add_epi32(a->vec[i].vec[j], a->vec[i].vec[j]);
        }
}

/*************************************************
 * Name:        polyfixvecl_round
 *
 * Description: rounds a fixed polynomial vector of length L
 *
 * Arguments:   - polyvecl *a: output integer polynomial vector
 *              - polyfixvecl *b: input fixed polynomial vector
 **************************************************/
void polyfixvecl_round(polyvecl *a, const polyfixvecl *b) {
    unsigned i;

    for (i = 0; i < L; ++i)
        polyfix_round(&a->vec[i], &b->vec[i]);
}

/*************************************************
 * Name:        polyfixveclk_norm2
 *
 * Description: Calculates L2 norm of a fixed point polynomial vector with
 *length L + K The result is L2 norm * LN similar to the way polynomial is
 *usually stored
 *
 * Arguments:   - polyfixvecl *a: polynomial vector with length L to calculate
 *                norm
 *              - polyfixveck *a: polynomial vector with length K to calculate
 *                norm
 **************************************************/
uint64_t polyfixveclk_sqnorm2(const polyfixvecl *a, const polyfixveck *b) {
    unsigned int i, j;

    union {
        __m256i vec;
        uint64_t arr[4];
    } sum = {.arr={0}};
    __m256i reg[4];

    for (i = 0; i < L; ++i) {
        for (j = 0; j < N/8; ++j)
        {
            reg[0] = _mm256_srli_epi64(a->vec[i].vec[j], 32);
            reg[1] = _mm256_mul_epi32(a->vec[i].vec[j], a->vec[i].vec[j]);
            reg[2] = _mm256_mul_epi32(reg[0], reg[0]);
            reg[3] = _mm256_add_epi64(reg[1], reg[2]);
            sum.vec = _mm256_add_epi64(sum.vec, reg[3]);
        }
    }

    for (i = 0; i < K; ++i) {
        for (j = 0; j < N/8; ++j)
        {
            reg[0] = _mm256_srli_epi64(b->vec[i].vec[j], 32);
            reg[1] = _mm256_mul_epi32(b->vec[i].vec[j], b->vec[i].vec[j]);
            reg[2] = _mm256_mul_epi32(reg[0], reg[0]);
            reg[3] = _mm256_add_epi64(reg[1], reg[2]);
            sum.vec = _mm256_add_epi64(sum.vec, reg[3]);
        }
    }

    return sum.arr[0] + sum.arr[1] + sum.arr[2] + sum.arr[3];
}

/* fixpoint_mul_rnd13(x, y, 0) for four full-precision values x and a common y.
   With x = x1 2^48 + x0 and y = y1 2^48 + y0 (fp96_76 limbs), fixpoint_mul
   followed by the rounding of mul_rnd13 equals
     floor((A + y1 x + x1 y0 + 2^27 + 2^90) / 2^91),  A = round(x0 y0 / 2^48),
   which is evaluated exactly in 24-bit limbs. Requires x0, y0 < 2^48,
   x1 < 2^32 (x1 < 167 * 2^24 for the Gaussian values) and y1 < 2^48. */
static inline __m256i mul_rnd13_x4(const __m256i x0, const __m256i x1,
                                   const __m256i b0, const __m256i b1,
                                   const __m256i c0, const __m256i c1) {
  const __m256i m24 = _mm256_set1_epi64x((1 << 24) - 1);
  __m256i a0 = _mm256_and_si256(x0, m24), a1 = _mm256_srli_epi64(x0, 24);
  __m256i z0 = _mm256_and_si256(x1, m24), z1 = _mm256_srli_epi64(x1, 24);
  __m256i lo = _mm256_mul_epu32(a0, b0);
  __m256i m = _mm256_add_epi64(_mm256_mul_epu32(a0, b1), _mm256_mul_epu32(a1, b0));
  __m256i A = _mm256_add_epi64(lo, _mm256_set1_epi64x(1LL << 47));
  A = _mm256_srli_epi64(_mm256_add_epi64(_mm256_srli_epi64(A, 24), m), 24);
  A = _mm256_add_epi64(A, _mm256_mul_epu32(a1, b1));
  __m256i k0 = _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(c0, a0), _mm256_mul_epu32(z0, b0)), A);
  __m256i k1 = _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(c0, a1), _mm256_mul_epu32(c1, a0)),
                                _mm256_add_epi64(_mm256_mul_epu32(z0, b1), _mm256_mul_epu32(z1, b0)));
  __m256i k2 = _mm256_add_epi64(_mm256_add_epi64(_mm256_mul_epu32(c0, z0), _mm256_mul_epu32(c1, a1)),
                                _mm256_mul_epu32(z1, b1));
  __m256i k3 = _mm256_add_epi64(_mm256_mul_epu32(c0, z1), _mm256_mul_epu32(c1, z0));
  __m256i k4 = _mm256_mul_epu32(c1, z1);
  k1 = _mm256_add_epi64(k1, _mm256_set1_epi64x(1 << 3));  /* 2^27 */
  k3 = _mm256_add_epi64(k3, _mm256_set1_epi64x(1 << 18)); /* 2^90 */
  k1 = _mm256_add_epi64(k1, _mm256_srli_epi64(k0, 24));
  k2 = _mm256_add_epi64(k2, _mm256_srli_epi64(k1, 24));
  k3 = _mm256_add_epi64(k3, _mm256_srli_epi64(k2, 24));
  k4 = _mm256_add_epi64(k4, _mm256_srli_epi64(k3, 24));
  return _mm256_srli_epi64(_mm256_add_epi64(_mm256_and_si256(k3, m24), _mm256_slli_epi64(k4, 24)), 19);
}

/* y = (-1)^sign * fixpoint_mul_rnd13(samples, s) for N full-precision samples */
static void mul_rnd13_avx(polyfix *y, const fp96_76 samples[N], const uint8_t signs[N/8], const fp96_76 *s)
{
  const __m256i m24 = _mm256_set1_epi64x((1 << 24) - 1);
  const __m256i b0 = _mm256_and_si256(_mm256_set1_epi64x((int64_t)s->limb48[0]), m24);
  const __m256i b1 = _mm256_set1_epi64x((int64_t)(s->limb48[0] >> 24));
  const __m256i c0 = _mm256_and_si256(_mm256_set1_epi64x((int64_t)s->limb48[1]), m24);
  const __m256i c1 = _mm256_set1_epi64x((int64_t)(s->limb48[1] >> 24));
  const __m256i idx = _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7);
  const __m256i bit = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
  size_t i;
  for (i = 0; i < N / 8; i++) {
    __m256i r[2];
    for (int h = 0; h < 2; h++) {
      const uint64_t *p = &samples[8 * i + 4 * h].limb48[0];
      __m256i v0 = _mm256_loadu_si256((const __m256i *)p);       /* s0.l0 s0.l1 s1.l0 s1.l1 */
      __m256i v1 = _mm256_loadu_si256((const __m256i *)(p + 4)); /* s2.l0 s2.l1 s3.l0 s3.l1 */
      __m256i x0 = _mm256_permute4x64_epi64(_mm256_unpacklo_epi64(v0, v1), 0xD8);
      __m256i x1 = _mm256_permute4x64_epi64(_mm256_unpackhi_epi64(v0, v1), 0xD8);
      r[h] = mul_rnd13_x4(x0, x1, b0, b1, c0, c1);
    }
    /* low 32 bits of r[0] (coefficients 0..3) and r[1] (4..7), in order */
    __m256i v = _mm256_blend_epi32(r[0], _mm256_slli_epi64(r[1], 32), 0xAA);
    v = _mm256_permutevar8x32_epi32(v, idx);
    /* apply the signs: (v ^ m) - m with m = -(sign bit) */
    __m256i m = _mm256_and_si256(_mm256_srlv_epi32(_mm256_set1_epi32(signs[i]), bit), _mm256_set1_epi32(1));
    m = _mm256_sub_epi32(_mm256_setzero_si256(), m);
    y->vec[i] = _mm256_sub_epi32(_mm256_xor_si256(v, m), m);
  }
}

uint16_t polyfixveclk_sample_hyperball(polyfixvecl *y1, polyfixveck *y2, uint8_t *b, 
                                       const uint8_t seed[CRHBYTES],
                                       const uint16_t nonce) {
    uint16_t ni = nonce;
    fp96_76 samples[N * (L + K)];
    fp96_76 sqsum, invsqrt;
    unsigned int i;
    uint8_t signs[N * (L + K) / 8];

    do {
        sqsum.limb48[0] = 0;
        sqsum.limb48[1] = 0;
        
/*#ifdef HAETAE_USE_AES
        sample_gauss_N(&samples[0], &signs[0], &sqsum, seed, ni++, N + 1);
        sample_gauss_N(&samples[N], &signs[N / 8], &sqsum, seed, ni++, N + 1);

        for (i = 2; i < L + K; i++)
            sample_gauss_N(&samples[N * i], &signs[N / 8 * i], &sqsum, seed,
                           ni++, N);
#else*/
#if K == 2 && L == 4
        sample_gauss_N_4x(  &samples[0],   &samples[N], &samples[2*N], &samples[3*N],
                              &signs[0],   &signs[N/8], &signs[2*N/8], &signs[3*N/8],
                          &sqsum, seed, 
                                     ni,          ni+1,          ni+2,          ni+3,
                                    N+1,           N+1,             N,             N);
        sample_gauss_N_4x(&samples[4*N], &samples[5*N],          NULL,          NULL,
                          &signs[4*N/8], &signs[5*N/8],     &signs[0],   &signs[N/8],
                          &sqsum, seed, 
                                   ni+4,          ni+5,            ni,          ni+1,
                                      N,             N,             0,             0);
#elif K == 3 && L == 6
        sample_gauss_N_4x(  &samples[0],   &samples[N], &samples[2*N], &samples[3*N],
                              &signs[0],   &signs[N/8], &signs[2*N/8], &signs[3*N/8],
                          &sqsum, seed, 
                                     ni,          ni+1,          ni+2,          ni+3,
                                    N+1,           N+1,             N,             N);
        sample_gauss_N_4x(&samples[4*N], &samples[5*N], &samples[6*N], &samples[7*N],
                          &signs[4*N/8], &signs[5*N/8], &signs[6*N/8], &signs[7*N/8],
                          &sqsum, seed, 
                                   ni+4,          ni+5,          ni+6,          ni+7,
                                      N,             N,             N,             N);
        sample_gauss_N(&samples[8*N], &signs[8*N/8], &sqsum, seed, ni+8, N);
#elif K == 4 && L == 7
        sample_gauss_N_4x(  &samples[0],   &samples[N], &samples[2*N], &samples[3*N],
                              &signs[0],   &signs[N/8], &signs[2*N/8], &signs[3*N/8],
                          &sqsum, seed, 
                                     ni,          ni+1,          ni+2,          ni+3,
                                    N+1,           N+1,             N,             N);
        sample_gauss_N_4x(&samples[4*N], &samples[5*N], &samples[6*N], &samples[7*N],
                          &signs[4*N/8], &signs[5*N/8], &signs[6*N/8], &signs[7*N/8],
                          &sqsum, seed, 
                                   ni+4,          ni+5,          ni+6,          ni+7,
                                      N,             N,             N,             N);
        sample_gauss_N_4x(&samples[8*N], &samples[9*N],&samples[10*N],          NULL,
                          &signs[8*N/8], &signs[9*N/8],&signs[10*N/8],     &signs[0],
                          &sqsum, seed, 
                                   ni+8,          ni+9,         ni+10,            ni,
                                      N,             N,             N,             0);
#else
#error
#endif
        ni += K + L;
//#endif

        // approximate the inverse square root of sqsum / 2, rescaled (one rounding of the input)
        fixpoint_newton_invsqrt_scaled(&invsqrt, &sqsum);
        fixpoint_mul_high(&sqsum, &invsqrt,
                          (uint64_t)(B0 * LN + SQNM / 2)
                              << (28 - 13 - INVSQRT_SHIFT / 2));

        for (i = 0; i < L; i++)
            mul_rnd13_avx(&y1->vec[i], &samples[i * N], &signs[i * N / 8], &sqsum);
        for (i = L; i < K + L; i++)
            mul_rnd13_avx(&y2->vec[i - L], &samples[i * N], &signs[i * N / 8], &sqsum);
    } while (polyfixveclk_sqnorm2(y1, y2) > B0SQ * LN * LN);

    {
      uint8_t tmp[CRHBYTES + 2];
      for (i = 0; i < CRHBYTES; i++)
      {
        tmp[i] = seed[i];
      }
      tmp[CRHBYTES + 0] = ni >> 0;
      tmp[CRHBYTES + 1] = ni >> 8;
      shake256(b, 1, tmp, CRHBYTES+2);
    }

    return ni;
}
